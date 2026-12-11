"""Replace six long zero predicates with high-distance binary projections."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import struct
import sys
import zipfile

import numpy as np

from reuse_full import STATE, archive


def reference_and_windows(source):
    sys.path.insert(0,str(source.resolve()))
    from phase_connector_audit import DELTA_SHA, PARENT, PARENT_FILE, SHA, SOURCE, locate
    from phase_projection import BOUNDARIES
    from audit_basis import Tape
    from compact_charts import Builder, read_parent, tape_digest
    from transfer_command_reduction import read_delta, verified_delta

    builder=Builder(read_parent(PARENT_FILE))
    original=builder.circuit((0,-1),(4096,4096))
    if tape_digest(original,builder.tape)!=PARENT:
        raise ValueError('the common parent did not reproduce')
    manifest,edits=read_delta((SOURCE/'reconstruction.zip').read_bytes(),DELTA_SHA,SHA)
    parent=verified_delta(builder,original,manifest,edits)
    index=next(i for i,piece in enumerate(original.pieces) if piece is builder.body)
    offset=sum(piece.sizes[0] for piece in original.pieces[:index])
    splices=[(lo-offset,hi-offset,data) for lo,hi,data in edits[0]]
    body=parent.pieces[index]
    t=Tape.__new__(Tape)
    t.planes=dict(enumerate(body.planes,1))
    t.ops=np.frombuffer(body.planes[0],np.uint8)
    t.operands={i:np.frombuffer(p,'<u4') for i,p in enumerate(body.planes[1:],2)}
    t.h=(2,parent.num_qubits,parent.num_bits,parent.num_registers)
    t.header=(b'',*t.h)
    windows=[(locate(lo,splices),locate(hi,splices),degree,scratch) for lo,hi,degree,scratch in BOUNDARIES]
    return parent,body,t,index,windows,builder.tape


def rewire(parent,body,t,index,windows,alias):
    from phase_projection import certify_phase, read_rows, schedule, signed_phase, verify_dead_coins
    from audit_basis import Tape
    from replay659 import Circuit, Ops, Piece, small
    from transfer_command_reduction import patch_body

    marks=t.geometry((0,len(t.ops),*(p for a,b,_,_ in windows for p in (a,b))))
    verify_dead_coins(t,windows,marks)
    edits=[[] for _ in range(9)]
    fresh=parent.num_bits
    notes=[]
    for first,last,degree,scratch in windows:
        old=list(read_rows(t,first,last,marks))
        left=old[:degree]
        if any(op!=17 for op,*_ in left) or old[-degree:]!=left[::-1]:
            raise ValueError('exact native predicate has an unexpected polarity')
        controls=tuple(row[1] for row in left)
        if len(set(controls))!=degree or set(scratch)&set(controls):
            raise ValueError('native predicate aliases its scratch')
        certify_phase(old[degree:-degree],controls,scratch)

        pivot,selected=controls[0],controls[1:]
        _,_,small_hmr,_=schedule(len(selected),len(scratch),True)
        prior_hmr=sum(row[0] in (18,80) for row in old)
        if small_hmr>prior_hmr:
            raise ValueError('the projected routine would shift the following HMR seeds')
        inner=Ops()
        signed_phase(inner,selected,scratch,iter(range(fresh,fresh+small_hmr)))
        fresh+=small_hmr
        aux=small('rank-reduced signed predicate',inner,False)
        check=Tape.__new__(Tape)
        check.ops=np.frombuffer(aux.planes[0],np.uint8)
        check.operands={i:np.frombuffer(p,'<u4') for i,p in enumerate(aux.planes[1:],2)}
        start=len(selected)
        end=len(check.ops)-start
        certify_phase(read_rows(check,start,end,check.geometry((start,))),selected,scratch)

        outer=Ops()
        for q in selected:
            outer.op(33,pivot,q)
        lead=small('deviations from pivot',outer,False)
        after=Ops()
        for q in reversed(selected):
            after.op(33,pivot,q)
        for _ in range(prior_hmr-small_hmr):
            after.op(18,scratch[0])
        tail=small('restore predicate coordinates and measurement count',after,False)
        replacement=tuple(b''.join(m.planes[j] for m in (lead,aux,tail)) for j in range(9))
        for j in range(9):
            lo,hi=marks[first][j],marks[last][j]
            if lo!=hi or replacement[j]:
                edits[j].append((lo,hi,replacement[j]))
        notes.append(dict(first=first,last=last,controls=controls,pivot=pivot,old_degree=degree,
                          projected_degree=len(selected),kernel_nonzero='1'*degree,
                          old_paid=sum(row[0]&127 in (48,49,50) for row in old),
                          projected_static_paid=sum(op&127 in (48,49,50) for op in replacement[0]),
                          quantum_work=list(scratch),prior_measurement_count=prior_hmr,
                          projected_hmr_count=small_hmr))
    revised=tuple(patch_body(raw,0,edits[j]) for j,raw in enumerate(body.planes))
    pieces=list(parent.pieces)
    pieces[index]=Piece('reversible decoder with rank-reduced phase tail',revised,False)
    return Circuit(alias,pieces,{},fresh),notes,edits


def save_delta(path,parent,candidate,body_index,edits,parent_sha,sha):
    sizes={str(i+1):sum(part.sizes[i] for part in candidate.pieces) for i in range(9)}
    manifest=dict(parent_sha256=parent_sha,sha256=sha,qubits=candidate.num_qubits,
                  classical_bits=candidate.num_bits,instructions=len(candidate),sizes=sizes)
    with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED) as out:
        out.writestr('manifest.json',json.dumps(manifest,indent=2)+'\n')
        for i,column in enumerate(edits):
            offset=sum(part.sizes[i] for part in parent.pieces[:body_index])
            data=b''.join(struct.pack('<QQQ',lo+offset,hi+offset,len(change))+change for lo,hi,change in column)
            out.writestr(f'plane-{i+1}.bin',data)


def audit_official_errors(folder, parent, candidate, source, revised, interface, measure, sha):
    failures=[]
    for label,salt in (('default',''),('notebook','notebook-verification')):
        rows=measure.read_lines(folder/f'{label}.jsonl')
        seeds=[(r['start'],int(r['sample_seed']),int(r['measurement_seed'])) for r in rows]
        if seeds!=measure.seed_pairs(sha,salt):
            raise ValueError('candidate receipt uses different seeds')
        for receipt in rows:
            if receipt['value'] or receipt['phase']:
                sample=int(receipt['sample_seed'])
                coin=int(receipt['measurement_seed'])
                vectors=measure.ordinary(sample)
                old=measure.raw_batch(source,parent,interface,*vectors,coin,capture_state=True)
                new=measure.raw_batch(revised,candidate,interface,*vectors,coin,capture_state=True)
                if any(new[k]!=receipt[k] for k in ('paid','value','phase')):
                    raise ValueError('candidate no longer reproduces the official errors')
                failures.append(dict(label=label,receipt=receipt,parent=old,candidate=new,
                                     differences=[key for key in STATE if key not in ('sample_seed','measurement_seed') and
                                                  key in old and old[key]!=new[key]]))
    measure.json_write(folder/'official-error-pairs.json',failures)
    print('ERROR PAIRS',[(row['label'],row['receipt']['start'],row['parent']['value'],
                          row['parent']['phase'],row['differences']) for row in failures],flush=True)


def run(args):
    parent,body,t,index,windows,alias=reference_and_windows(args.source)
    from phase_connector_audit import ENGINE, SHA, SOURCE
    from compact_charts import FoldedRuntime, measure, tape_digest, official_both

    args.out.mkdir(parents=True,exist_ok=True)
    candidate,cuts,edits=rewire(parent,body,t,index,windows,alias)
    digest=tape_digest(candidate,alias)
    if (candidate.num_qubits!=900 or candidate.num_bits>699050 or len(candidate)>268435456 or
        candidate.counts.num_toffoli_like >= parent.counts.num_toffoli_like):
        raise ValueError('width, instruction limit, or static paid condition failed')
    record=dict(sha256=digest,parent_sha256=SHA,qubits=900,instructions=len(candidate),
                static_paid=candidate.counts.num_toffoli_like,parent_static_paid=parent.counts.num_toffoli_like,
                predicate_kind='one-error-pattern projection; not a universally exact zero test',cuts=cuts)
    make=lambda c: FoldedRuntime(ENGINE,c,scored_only=True,fuse_gray=True,extra_seams=True)
    old,new=make(parent),make(candidate)
    q,m,a=measure.official.validate_registers(parent,measure.SPEC)
    interface=measure.km.array(q),measure.km.array(m),a
    if args.audit:
        audit_official_errors(args.out,parent,candidate,old,new,interface,measure,digest)
        return
    measure.json_write(args.out/'build.json',record)
    save_delta(args.out/'delta.zip',parent,candidate,index,edits,SHA,digest)
    print('FULL',digest,len(candidate),record['static_paid'],flush=True)
    ordinary=sum([measure.read_lines(SOURCE/f'{label}.jsonl')[:args.batches] for label in ('default','notebook')],[])

    def paired(source):
        vectors=measure.ordinary(int(source['sample_seed']))
        coin=int(source['measurement_seed'])
        ids=dict(sample_seed=source['sample_seed'],measurement_seed=source['measurement_seed'],start=source['start'])
        before=ids | measure.raw_batch(old,parent,interface,*vectors,coin,capture_state=True)
        after=ids | measure.raw_batch(new,candidate,interface,*vectors,coin,capture_state=True)
        if any(before[k]!=source[k] for k in ('paid','phase','value')):
            raise ValueError('pinned reference batch changed')
        return dict(parent=before,candidate=after,differences=[k for k in STATE if before[k]!=after[k]])

    with ThreadPoolExecutor(max_workers=2) as pool:
        pair=list(pool.map(paired,ordinary))
    shots=256*len(pair)
    means={k:sum(p[k]['paid'] for p in pair)/shots for k in ('parent','candidate')}
    measure.json_write(args.out/'paired.json',dict(shots=shots,mean_paid=means,sha256=digest,pair=pair))
    print('PAIRED',shots,means, [r['differences'] for r in pair],flush=True)
    if any(row['differences'] for row in pair) or means['candidate']>=means['parent']:
        raise ValueError('the rank-reduced phase did not pass the matched comparison')
    if args.kmb:
        record['file']=archive(candidate,alias,args.out,digest,label='phase_projection')
        measure.json_write(args.out/'build.json',record)
    if args.official:
        official_both(new,candidate,digest,args.out,args.workers,('', 'notebook-verification'),paid_limit=None)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--batches',type=int,default=2)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--kmb',action='store_true')
    p.add_argument('--official',action='store_true')
    p.add_argument('--audit',action='store_true')
    run(p.parse_args())
