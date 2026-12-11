"""Certify affine paid-gate rewrites, emit a complete KMB, and measure it."""

import argparse
from bisect import bisect_left
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np
import zstandard as zstd

from scan_map import environment


HERE = Path(__file__).resolve().parent
PAID = ('CCX', 'CCZ', 'CSWAP')
STATE = ('input_sha256', 'measurement_seed', 'quantum_sha256', 'raw_phase_bits',
         'value_bits', 'error_bits', 'syndrome', 'ancilla', 'mask', 'value', 'phase')


@dataclass(frozen=True)
class Rewrite:
    mode: str
    first: int
    last: int
    a: int
    b: int
    target: int
    c: int
    saved: int
    span: int

    @property
    def begin(self):
        return self.last if self.mode.startswith('one_') else self.first


def scan(dll, body, path):
    fn = ct.CDLL(str(dll)).scan_affine
    fn.argtypes = [ct.POINTER(ct.c_void_p),ct.POINTER(ct.c_uint64),ct.c_uint32,ct.c_wchar_p]
    fn.restype = ct.c_int
    addresses = (ct.c_void_p*9)(*(np.frombuffer(p,np.uint8).ctypes.data for p in body.planes))
    sizes = (ct.c_uint64*9)(*body.sizes)
    if fn(addresses,sizes,900,str(path.resolve())):
        raise ValueError('affine scan failed')


def choose(rows):
    plan = set()
    for line in rows.splitlines():
        if line:
            rule,*rest=line.split()
            plan.add(Rewrite(rule,*map(int,rest)))
    result, starts = [], []
    for rule in sorted(plan,key=lambda s:(-s.saved,s.span,s.first,s.last,s.mode,s.a,s.b,s.c)):
        i=bisect_left(starts,rule.begin)
        if i and result[i-1].last >= rule.begin:
            continue
        if i < len(starts) and starts[i] <= rule.last:
            continue
        starts.insert(i,rule.begin)
        result.insert(i,rule)
    if not result:
        raise ValueError('no disjoint paid-saving candidate found on the parent')
    return result


def read_controls(op):
    code,a,b,c,_,_=op
    return {0:(),16:(a,),17:(),18:(a,),32:(a,b),33:(a,),34:(a,b),
            48:(a,b,c),49:(a,b),50:(a,b,c),64:(),65:(),66:(),80:(a,)}[code&127]


def track(rows):
    """Exact symbolic rows. Nonlinear writes share a symbol only for equal operand forms."""
    q = [1 << (i+1) for i in range(900)]
    products = {}
    atom = 901

    def fresh():
        nonlocal atom
        out = 1 << atom
        atom += 1
        return out

    for code,a,b,c,_,_ in rows:
        bare=code&127
        conditional=bool(code&128)
        if bare == 1:
            raise ValueError('affine certificate crosses a branch boundary')
        if bare in (17,18,80):
            q[a] = fresh() if conditional else q[a]^1 if bare==17 else 0
        elif bare==33:
            q[b] = fresh() if conditional else q[a]^q[b]
        elif bare==34:
            if conditional:
                q[a],q[b]=fresh(),fresh()
            else:
                q[a],q[b]=q[b],q[a]
        elif bare==49:
            if conditional:
                q[c]=fresh()
            else:
                x,y=q[a],q[b]
                if not x or not y:
                    prod=0
                elif x==1 or y==1 or x==y:
                    prod=y if x==1 else x
                else:
                    key=tuple(sorted((x,y)))
                    if key not in products:
                        products[key]=fresh()
                    prod=products[key]
                q[c]^=prod
        elif bare==50:
            q[b],q[c]=fresh(),fresh()
        elif bare not in (0,16,32,48,64,65,66):
            raise ValueError(f'unmodeled opcode {code:#x}')
    return q


def certify(site, rows):
    old, nxt = rows[0], rows[-1]
    mode,a,b,t,c=site.mode,site.a,site.b,site.target,site.c
    if mode.startswith('one_'):
        q=track(rows[:-1])
        inputs=nxt[1:4 if nxt[0]==48 else 3]
        forms={q[k] for k in inputs}
        if 0 in forms or any((x^1) in forms for x in forms):
            if mode != ('one_drop_x' if nxt[0]==49 else 'one_drop_z'):
                raise ValueError('invalid zero product simplification')
            return
        forms.discard(1)
        if nxt[0]==49 and nxt[3]==t and (mode,forms) in (('one_to_x',set()),('one_to_cx',{q[c]})):
            return
        if nxt[0]==48 and (mode,forms) in (('one_to_neg',set()),('one_to_z',{q[a]}),('one_to_cz',{q[a],q[b]})):
            return
        raise ValueError('invalid affine wire simplification')
    phase=mode.endswith('_z') or mode=='to_cz'
    code=48 if phase else 49
    if old[0]!=code or nxt[0]!=code or set(nxt[1:4])!={a,b,t}:
        raise ValueError(f'endpoint mismatch at {site.first}')
    if not phase and mode!='fanout' and (old[3]!=t or nxt[3]!=t):
        raise ValueError('X on a different target')
    if mode=='fanout' and (old[3]!=c or nxt[3]!=t or c in (a,b,t)):
        raise ValueError('fanout target mismatch')
    if not phase and any(old[3] in read_controls(op) for op in rows[1:]):
        raise ValueError('a delayed target is read before the second insertion')
    # Omit the old X while checking the forms used by the replacement. The
    # unread-target check above lets all its old controls and other rows agree.
    q=track(rows[1:-1])
    if mode in ('drop_x','fanout'):
        if set(1<<(i+1) for i in old[1:3]) != {q[a],q[b]}:
            raise ValueError('the two complete products differ')
    elif mode=='drop_z':
        if set(1<<(i+1) for i in old[1:4]) != {q[a],q[b],q[t]}:
            raise ValueError('the phase products differ')
    else:
        before={1<<(i+1) for i in old[1:4 if phase else 3]}
        common={q[a],q[b]} if phase else {q[a]}
        if not common <= before or len(before-common)!=1:
            raise ValueError('shared factors are absent at the first occurrence')
        latter=q[t] if phase else q[b]
        removed,=before-common
        if mode in ('to_cx','to_cz'):
            if removed^latter != 1:
                raise ValueError('expected complementary affine controls')
        elif removed!=q[c] or c in (a,b,t):
            raise ValueError('the carried affine factor differs or aliases a port')


def splice(parent, tape, body_idx, plan, read_rows):
    from replay659 import Circuit, Ops, Piece, small
    from transfer_command_reduction import patch_body

    marks = tape.geometry((0,len(tape.ops),*(p for s in plan for p in (s.first,s.first+1,s.last,s.last+1))))
    changes=[[] for _ in range(9)]

    def add(begin,end,replacement):
        for i in range(9):
            a,b=marks[begin][i],marks[end][i]
            c=replacement.planes[i] if replacement else b''
            if a!=b or c:
                changes[i].append((a,b,c))

    for site in plan:
        certify(site,list(read_rows(tape,site.first,site.last+1,marks)))
        mode,a,b,t,c=site.mode,site.a,site.b,site.target,site.c
        if not mode.startswith('one_'):
            add(site.first,site.first+1,None)
        ops=Ops()
        if mode=='fanout':
            ops.op(33,c,t)
            ops.op(49,a,b,c)
            ops.op(33,c,t)
        elif mode=='merge_x':
            ops.op(33,c,b)
            ops.op(49,a,b,t)
            ops.op(33,c,b)
        elif mode=='merge_z':
            ops.op(33,c,t)
            ops.op(48,a,b,t)
            ops.op(33,c,t)
        elif mode=='to_cx':
            ops.op(33,a,t)
        elif mode=='to_cz':
            ops.op(32,a,b)
        elif mode=='one_to_x':
            ops.op(17,t)
        elif mode=='one_to_cx':
            ops.op(33,c,t)
        elif mode=='one_to_neg':
            ops.op(0)
        elif mode=='one_to_z':
            ops.op(16,a)
        elif mode=='one_to_cz':
            ops.op(32,a,b)
        elif mode not in ('drop_x','drop_z','one_drop_x','one_drop_z'):
            raise ValueError('unknown rewrite')
        add(site.last,site.last+1,small('affine paid replacement',ops,False))
    body = parent.pieces[body_idx]
    revised = tuple(patch_body(raw,0,edit) for raw,edit in zip(body.planes,changes,strict=True))
    pieces = list(parent.pieces)
    pieces[body_idx] = Piece('affine reused decoder',revised,False)
    alias = alias_for(parent)
    return Circuit(alias,pieces,{},parent.num_bits), alias, changes


def alias_for(circuit):
    from phase_exit_probe import alias_for as get
    return get(circuit)


def archive(circuit, alias, folder, digest, label='affine_paid'):
    output = folder/f'GVQCC_900Q_{digest[:8]}_{label}.kmb.zst'
    if not output.exists():
        partial=output.with_suffix('.zst.partial')
        try:
            params=zstd.ZstdCompressionParameters.from_level(3,window_log=29,enable_ldm=1,ldm_hash_log=22)
            with partial.open('wb') as f, zstd.ZstdCompressor(compression_params=params).stream_writer(f) as sink:
                circuit.serialize(alias,sink.write)
            partial.replace(output)
        except BaseException:
            partial.unlink(missing_ok=True)
            raise
    with output.open('rb') as f, zstd.ZstdDecompressor(max_window_size=1<<31).stream_reader(f) as raw:
        if hashlib.file_digest(raw,'sha256').hexdigest()!=digest:
            raise ValueError('the reopened full KMB differs from the Native image')
    return dict(file=str(output),bytes=output.stat().st_size,compressed_sha256=hashlib.file_digest(output.open('rb'),'sha256').hexdigest())


def run(args):
    args.out.mkdir(parents=True,exist_ok=True)
    parent,tape,index,_,parent_sha,read_rows=environment(args.source)
    from phase_connector_audit import ENGINE, SOURCE
    from compact_charts import FoldedRuntime, measure, tape_digest, official_both

    records=args.out/'candidates.tsv'
    if not records.exists():
        scan(args.dll,parent.pieces[index],records)
    plan=choose(records.read_text(encoding='ascii'))
    goal,alias,changes=splice(parent,tape,index,plan,read_rows)
    digest=tape_digest(goal,alias)
    n=sum(s.saved for s in plan)
    if (goal.num_qubits,goal.num_bits)!=(900,parent.num_bits) or len(goal)>268435456:
        raise ValueError('900Q benchmark dimensions changed')
    if parent.counts.num_toffoli_like-goal.counts.num_toffoli_like != n:
        raise ValueError('the serialized paid count differs from certified operations')
    meta=dict(sha256=digest,parent_sha256=parent_sha,qubits=900,instructions=len(goal),
              old_instructions=len(parent),classical_bits=goal.num_bits,static_paid=goal.counts.num_toffoli_like,
              parent_static_paid=parent.counts.num_toffoli_like,rewrites=len(plan),static_paid_saved=n,
              max_span=max(s.span for s in plan))
    measure.json_write(args.out/'sites.json',[vars(s) for s in plan])
    print('FULL',json.dumps(meta),flush=True)
    if args.kmb:
        meta['file_identity']=archive(goal,alias,args.out,digest)
    measure.json_write(args.out/'build.json',meta)
    runtime=lambda c: FoldedRuntime(ENGINE,c,scored_only=True,fuse_gray=True,extra_seams=True)
    native_old,native_new=runtime(parent),runtime(goal)
    s,m,w=measure.official.validate_registers(parent,measure.SPEC)
    interface=measure.km.array(s),measure.km.array(m),w
    chosen=[]
    for filename in ('default.jsonl','notebook.jsonl'):
        chosen.extend(measure.read_lines(SOURCE/filename)[:args.batches])

    def paired(row):
        data=measure.ordinary(int(row['sample_seed']))
        seed=int(row['measurement_seed'])
        inputs = dict(sample_seed=str(row['sample_seed']),measurement_seed=str(seed))
        old=inputs | measure.raw_batch(native_old,parent,interface,*data,seed,capture_state=True)
        new=inputs | measure.raw_batch(native_new,goal,interface,*data,seed,capture_state=True)
        if any(old[key]!=row[key] for key in ('paid','phase','value')) or any(old[k]!=new[k] for k in STATE):
            raise ValueError('same-input full Native regression differs')
        return dict(start=row['start'],parent=old,candidate=new)

    with ThreadPoolExecutor(max_workers=min(args.workers,2)) as pool:
        both=list(pool.map(paired,chosen))
    shots=256*len(both)
    avg={name:sum(r[name]['paid'] for r in both)/shots for name in ('parent','candidate')}
    measure.json_write(args.out/'paired.json',dict(shots=shots,sha256=digest,paired=both,mean_paid=avg))
    print('PAIRED',shots,avg,flush=True)
    if args.official:
        official_both(native_new,goal,digest,args.out,min(args.workers,4),('', 'notebook-verification'),paid_limit=None)
        print('OFFICIAL',(args.out/'official.json').read_text(encoding='utf-8'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--dll',type=Path,default=HERE/'affine_products.dll')
    p.add_argument('--batches',type=int,default=2)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--official',action='store_true')
    p.add_argument('--kmb',action='store_true')
    run(p.parse_args())
