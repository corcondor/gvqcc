"""Port affine consolidation and three rank-96 multipliers to the exact four-chart 315.792k tape."""

import argparse
from bisect import bisect_left
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from importlib.metadata import version
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import re
import sys
import zipfile

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = HERE.parents[3] / 'referenced-chatgpt-conversation-this-is-an' / 'work'
sys.path[:0] = [str(OLD/'dqi-315072'/'rebase'), str(OLD/'full889'), str(HERE.parent/'global')]
import replay659 as native
from affine_plan import action, affine_columns, affine_plan
from apply_delta import SPLICE, apply_delta


MEASURE = spec_from_file_location('paired_792',HERE.parents[1]/'guarded-uncompute'/'prior'/'measure.py')
M = module_from_spec(MEASURE)
MEASURE.loader.exec_module(M)
ORIGINAL_INSTRUCTIONS = 479694312
ORIGINAL_PAID = 318481
ORIGINAL_MEAN = 315792.03515625
ORIGINAL_BITS = 1405026


@dataclass(frozen=True)
class Edit:
    start: int
    stop: int
    columns: dict


class Decoder:
    def __init__(self, kmb, *, columns=None):
        self.file = kmb
        planes = native.columns(kmb) if columns is None else columns
        self.columns = dict(zip(native.TAGS,planes,strict=True))
        self.ops = np.frombuffer(self.columns[1], np.uint8)
        self.offsets = {0: [0]*10}

    def index(self, positions):
        op = np.arange(256)
        arity = op >> 4 & 3
        flags = np.array([(arity == 3)]*3 + [(arity == 2)]*2 + [arity == 1, op & 64 != 0, op & 128 != 0],
                         dtype=np.int64)
        histogram = np.zeros(256, dtype=np.int64)
        cursor = 0
        for end in sorted(set(positions)):
            assert cursor <= end <= len(self.ops)
            while cursor < end:
                stop = min(end, cursor + (4<<20))
                histogram += np.bincount(self.ops[cursor:stop],minlength=256)
                cursor = stop
            self.offsets[end] = [0, end, *(4*(flags@histogram)).tolist()]

    def take(self, a, b):
        return {tag: self.columns[tag][self.offsets[a][tag]:self.offsets[b][tag]] for tag in native.TAGS}

    def read(self, a, b):
        columns = self.take(a,b)
        words = {tag: iter(columns[tag].cast('I')) for tag in range(2,10)}
        rows = []
        for raw in columns[1]:
            x = y = t = mask = bit = 0
            arity = raw >> 4 & 3
            if arity == 3:
                x,y,t = (next(words[k]) for k in (2,3,4))
            elif arity == 2:
                x,y = next(words[5]),next(words[6])
            elif arity == 1:
                x = next(words[7])
            if raw & 64: mask = next(words[8])
            if raw & 128: bit = next(words[9])
            rows.append((raw,x,y,t,mask,bit))
        assert all(next(w,None) is None for w in words.values())
        return rows

    def locate(self, pattern):
        start, count = self.file.cols[1]
        pc = self.file.m.find(pattern, start, start+count)
        assert pc >= start and self.file.m.find(pattern, pc+1, start+count) == -1
        return pc-start


def pack(rows):
    ops = native.Ops()
    for row in rows:
        ops.op(*row)
    return dict(zip(native.TAGS,native.small('edit',ops,False).planes,strict=True))


def load_tensor_sites(decoder, folder):
    choices = json.loads((folder/'kernels.json').read_text())
    sites = []
    for kernel in choices:
        start, cut = kernel['start'],kernel['cut']
        source = [list(map(int,line.split())) for line in (folder/f'rows_{cut}.txt').read_text().splitlines()]
        rows = [r[1:] for r in source if start <= r[0] < cut+274]
        assert len(rows) == cut+274-start
        start_new = decoder.locate(bytes(r[0] for r in rows[:-24]))
        sites.append(dict(kernel, start=start_new, cut=start_new+cut-start, rows=rows))
    return sites


def unused_reset_coins(decoder, starts):
    op = decoder.ops
    pc_list = np.flatnonzero((op==0x81)|(op==1)|(op==0x12))
    scopes, reset, stack = [], [], []
    for pc in pc_list:
        while len(scopes) < len(starts) and starts[len(scopes)] <= pc:
            scopes.append(tuple(stack))
        if len(scopes) == len(starts):
            break
        if op[pc] == 0x81:
            stack.append(int(pc))
        elif op[pc] == 1:
            stack.pop()
        elif not scopes:
            reset.append((int(pc),tuple(stack)))
    usable = [pc for pc,path in reset if all(scope[:len(path)] == path for scope in scopes)]
    if len(usable) < 24:
        raise ValueError('not enough discarded reset outcomes available in every recipient scope')
    return usable[:24]


def flag_site(decoder):
    """Match the 25-literal flag by the full forward and measurement gate sequence."""
    wires = (837,4,17,59,74,175,281,556,487,327,344,257,187,370,339,268,523,
             337,692,471,254,355,483,300,585)
    scratch = (15,63,276,156,2,291,48,307,385,429,217,210,261,69,40,7,83,26,
               219,189,179,85,188,78)
    pattern = bytes([33] + [17,49,17]*24 + [80,17,160,17]*23)
    starts = [m.start() for m in re.finditer(re.escape(pattern), decoder.columns[1])]
    decoder.index([x for start in starts for x in (start,start+len(pattern))])
    matches = []
    for start in starts:
        restore, *old = decoder.read(start,start+len(pattern))
        if restore[:3] != (33,837,4):
            continue
        expected = []
        controls = (wires[0],*scratch)
        for control, wire, target in zip(controls[:-1],wires[1:],scratch,strict=True):
            expected.extend([(17,wire,0,0,0,0), (49,control,wire,target,0,0), (17,wire,0,0,0,0)])
        coin = old[72][4]
        for i in reversed(range(23)):
            control, wire, target = controls[i],wires[i+1],scratch[i]
            expected.extend([(80,target,0,0,coin,0), (17,wire,0,0,0,0),
                             (160,control,wire,0,0,coin), (17,wire,0,0,0,0)])
        if old == expected:
            matches.append((start+1,old,wires,scratch))
    if len(matches) != 1:
        raise ValueError(f'expected one match for the 25-literal flag, found {len(matches)}')
    return matches[0]


def flag_edit(site,bits,width):
    lo, old, wires, scratch = site
    # The 24 random diagonals define a Toeplitz map from the omitted wires to
    # the retained wires. A nonzero tail induces a full-rank map on the seed.
    shear = [(161,tail,wire,0,0,bits+i+j)
             for j,tail in enumerate(reversed(wires[width:])) for i,wire in enumerate(wires[:width])]
    prefix = 3*(width-2)
    final = (49,scratch[width-3],wires[width-1],scratch[-1],0,0)
    discarded = scratch[width-2:-1]
    # The unused scratch remains zero. Keep the original draws before the next
    # live HMR, which overwrites the result bit used by the removed phase debt.
    padding = [(18,target,0,0,0,0) for target in reversed(discarded)]
    rows = shear + old[:prefix+1] + [final,old[prefix+2]] + padding + old[72+4*len(discarded):] + shear[::-1]
    assert sum(row[0] == 49 for row in rows) == width-1
    return Edit(lo,lo+len(old),pack(rows))


def projection_edits(decoder, folder, bits, flag_width):
    sites = load_tensor_sites(decoder,folder) if folder else []
    positions = [(s['start'],s['cut'],s['cut']+250,s['cut']+274) for s in sites]
    flag = flag_site(decoder) if flag_width else None
    targets = sorted([s['start'] for s in sites] + ([flag[0]] if flag else []))
    reset_pcs = unused_reset_coins(decoder,targets) if targets else []
    decoder.index([p for row in positions for p in row] + reset_pcs + [p+1 for p in reset_pcs])
    if sites:
        sys.path.insert(0,str(folder))
        import tensor_generate as generator
        generator.SEED = bits
        generator.SCRATCH = bits+24
        generator.MASK = bits+32
    edits = []
    for i, pc in enumerate(reset_pcs):
        ((raw,q,_,_,_,_),) = decoder.read(pc,pc+1)
        assert raw == 0x12
        edits.append(Edit(pc,pc+1,pack([(0x50,q,0,0,bits+i,0)])))
    if flag:
        edits.append(flag_edit(flag,bits,flag_width))
    details = []
    for site, (start,cut,phase_end,repay) in zip(sites,positions,strict=True):
        original = decoder.read(start,repay)
        assert all(a[:4] == tuple(b[:4]) for a,b in zip(original,site['rows'],strict=True))
        changed = generator.generate(decoder,start,cut,site['W'],site['C'],site['K'],0)
        assert [(lo,hi) for lo,hi,_ in changed] == [(start,phase_end),(repay,repay)]
        before = sum(op in (18,80) for op,*_ in original[:-24])
        after = sum((op & 127) in (18,80) for op,*_ in changed[0][2])
        assert before >= after
        # The generated phase routine proves all of C reset before leaving the window.
        changed[0][2].extend([(0x12,site['C'][0],0,0,0,0)]*(before-after))
        assert sum(op == 49 for op,*_ in original[:cut-start]) == 99
        for lo,hi,rows in changed:
            edits.append(Edit(lo,hi,pack(rows)))
        details.append(dict(body_start=start,body_cut=cut,removed_products=3,reset_padding=before-after))
    report = dict(reset_coin_sites=reset_pcs,multiplier_sites=details)
    if flag:
        report['flag_projection'] = dict(body_start=flag[0],old_width=25,new_width=flag_width,
                                         removed_products=25-flag_width,collision_bound=2**-flag_width)
    return edits, report, flag


def apply(decoder, affine, tensor):
    changes = list(tensor)
    fixed = sorted(changes,key=lambda x:x.start)
    starts = [x.start for x in fixed]
    count, saved = 0, 0
    linear = []
    for lo,hi,words in affine_plan(affine):
        i = bisect_left(starts,hi)
        if i and (lo < fixed[i-1].stop or lo < fixed[i-1].start < hi):
            continue
        linear.append((lo,hi,words))
    decoder.index([0,len(decoder.ops)] + [p for lo,hi,_ in linear for p in (lo,hi)] +
                  [p for e in fixed for p in (e.start,e.stop)])
    for lo,hi,words in linear:
        prepared = affine_columns(words)
        assert action(decoder.take(lo,hi)) == action(prepared)
        changes.append(Edit(lo,hi,prepared))
        count += 1
        saved += hi-lo-len(prepared[1])
    changes.sort(key=lambda e:e.start)
    assert all(a.stop <= b.start for a,b in zip(changes,changes[1:]))
    cols = []
    for tag in native.TAGS:
        buf = bytearray()
        cursor = 0
        for edit in changes:
            i,j = decoder.offsets[edit.start][tag],decoder.offsets[edit.stop][tag]
            buf.extend(decoder.columns[tag][cursor:i])
            buf.extend(edit.columns[tag])
            cursor = j
        buf.extend(decoder.columns[tag][cursor:])
        cols.append(buf)
    return native.Piece('ported decoder',tuple(cols),False), changes, dict(affine_windows=count,affine_instructions_saved=saved)


def write_delta(path, parent, body, prefix, decoder, changes, candidate, receipt, notices):
    manifest = receipt['build'] | dict(sizes={tag:sum(piece.sizes[tag-1] for piece in candidate.pieces)
                                             for tag in native.TAGS})
    geometry = ('命令数と古典ビット数は提出上限内です。' if manifest.get('geometry_within_limits') else
                '競技の命令数と古典ビット数の上限を超えています。')
    readme = (
        '# 900Q DQI回路差分\n\n'
        f"親のSHA-256が `{manifest['parent_sha256']}` の完全KMBに適用します。"
        f"通常の同一512入力で{receipt['reference_mean']:,.8f}から"
        f"{receipt['candidate_mean']:,.8f} paidに下がりました。\n\n"
        'Python 3で `python apply_delta.py parent.kmb archived-delta.zip rebuilt.kmb` を実行します。'
        '親は `dqi.kmb` を含むZIPまたは `.kmb.zst` でも指定できます。'
        '入出力に `.zst` を使う場合は `zstandard` が必要です。'
        '生成時に親と子の展開後SHA-256を照合します。\n\n'
        f"子の命令数は{manifest['instructions']:,}、古典ビット数は{manifest['classical_bits']:,}です。"
        f'{geometry}'
        f"1ショット当たりの追加衝突確率の上界は{manifest['collision_bound']:.3g}です。"
        'オンライン採点・提出・全回路のLean検証は未実施です。\n\n'
        'DQI回路の原設計者は Syed Asad Ali らです。Apache-2.0 の元のライセンスと帰属を同梱します。\n'
    )
    pending = path.with_name(path.name+'.partial')
    if path.exists():
        raise FileExistsError(path)
    handle = pending.open('xb')
    try:
        with handle, zipfile.ZipFile(handle,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as archive:
            archive.writestr('manifest.json',json.dumps(manifest,indent=2)+'\n')
            archive.writestr('paired-native.json',json.dumps(receipt,indent=2)+'\n')
            archive.writestr('README.md',readme)
            archive.write(HERE/'apply_delta.py','apply_delta.py')
            for name in ('LICENSE.txt','NOTICE'):
                archive.write(notices/name,name)
            for tag in native.TAGS:
                offset = sum(piece.sizes[tag-1] for piece in prefix)
                with archive.open(f'plane-{tag}.bin','w') as patch:
                    for edit in changes:
                        start = decoder.offsets[edit.start][tag]
                        stop = decoder.offsets[edit.stop][tag]
                        data = edit.columns[tag]
                        if start == stop and not data:
                            continue
                        patch.write(SPLICE.pack(offset+start,offset+stop,len(data)))
                        patch.write(data)
        with zipfile.ZipFile(pending) as archive:
            if archive.testzip() is not None:
                raise ValueError('delta ZIP failed CRC verification')
            receive, send = os.pipe()

            def send_parent():
                with os.fdopen(send,'wb') as stream:
                    parent.serialize(body,stream.write)

            with ThreadPoolExecutor(max_workers=1) as executor:
                sender = executor.submit(send_parent)
                with os.fdopen(receive,'rb') as stream:
                    digest = apply_delta(stream,lambda _:None,archive)
                sender.result()
        if digest != manifest['sha256']:
            raise ValueError('the independently applied delta differs from the measured KMB')
        pending.rename(path)
        print('Verified full delta reconstruction',digest,path.stat().st_size,flush=True)
    finally:
        if pending.is_file():
            pending.unlink()


def comparisons(reference, extended):
    rows = [json.loads(s) for s in reference.read_text(encoding='utf-8').splitlines()][:2]
    assert len(rows) == 2 and sum(row['paid'] for row in rows)/512 == ORIGINAL_MEAN
    for row in rows:
        sample,seed = (int(row[k]) for k in ('sample_seed','measurement_seed'))
        yield ('paired ordinary', M.ordinary(sample), seed, row)
    for i in range(2):
        yield ('stress', M.forced(i)[:3], 8110357+8191*i, None)
    if extended:
        for i in range(2):
            yield ('independent ordinary', M.ordinary(202612107920+i), 8220357+8191*i, None)


def evaluate(args, baseline, candidate, inputs):
    def run(circuit, label):
        runtime = native.FoldedRuntime(args.engine,circuit,scored_only=True,fuse_gray=False)
        syndrome,mask,ancilla = M.official.validate_registers(circuit,M.SPEC)
        wires = M.km.array(syndrome),M.km.array(mask),ancilla
        def batch(task):
            name, shot, coin, _ = task
            row = M.raw_batch(runtime,circuit,wires,*shot,coin,capture_state=True)
            print(label,name,row['paid'],row['value'],row['phase'],flush=True)
            return row
        with ThreadPoolExecutor(max_workers=args.workers) as workers:
            return list(workers.map(batch,inputs))

    before = run(baseline,'parent')
    after = run(candidate,'candidate')
    results = []
    for (case,_,seed,prior),old,new in zip(inputs,before,after,strict=True):
        assert old['input_sha256'] == new['input_sha256']
        if prior is not None:
            assert all(old[k] == prior[k] for k in ('paid','value','phase','input_sha256'))
        old_error,new_error = (M.unpack_hex(row['error_bits']) for row in (old,new))
        results.append(dict(panel=case,seed=seed,before=old,after=new,
                            saved_paid_per_shot=(old['paid']-new['paid'])/256,
                            identical_outputs=all(old[k] == new[k] for k in ('quantum_sha256','raw_phase_bits','error_bits')),
                            new_error_lanes=np.flatnonzero(new_error & ~old_error).tolist()))
    return results


def probe_flag(args,tape,decoder,before,cache,flag,inputs):
    start, _, wires, _ = flag
    prefix = decoder.ops[:start]
    depth = int(np.count_nonzero(prefix == 0x81) - np.count_nonzero(prefix == 1))
    assert depth > 0
    decoder.index([0,start])
    section = native.Piece('before flag',tuple(decoder.take(0,start).values()),False)
    marker = native.Ops()
    marker.op(0x41,m=ORIGINAL_BITS)
    for _ in range(depth):
        marker.op(1)
    pieces = before+[section,native.small('flag scope marker',marker,False)]
    probe = native.Circuit(tape,pieces,cache,width=ORIGINAL_BITS+1)
    runtime = native.FoldedRuntime(args.engine,probe,scored_only=True,fuse_gray=False)
    syndrome, masks, _ = M.official.validate_registers(probe,M.SPEC)
    q = M.km.array(syndrome)
    b = M.km.array([*masks,M.km.b(ORIGINAL_BITS)])

    def batch(task):
        panel,(sy,mask,_),seed,_ = task
        sim = runtime.Simulator(batch_size=M.LANES,debug_print=False,counting_operations=True,seed=seed)
        sim.use_same_registers_as(probe)
        sim.write_across_shots(q,M.bits_low_memory(sy,12))
        cbits = np.concatenate((M.bits_low_memory(mask,12),np.zeros((1,M.LANES),dtype=np.bool_)))
        sim.write_across_shots(b,cbits)
        sim.do(probe)
        active = np.unpackbits(sim.b[-1],bitorder='little').view(np.bool_)
        residual = np.unpackbits(sim.q[list(wires)],axis=1,bitorder='little').view(np.bool_)
        residual[0] ^= True  # The original AND tests the first wire in the opposite polarity.
        eligible = active & residual[args.flag_width:].any(axis=0)
        row = dict(panel=panel,seed=seed,active=int(active.sum()),
                   nonzero=int((active & residual.any(axis=0)).sum()),
                   omitted_nonzero={w:int((active & residual[w:].any(axis=0)).sum()) for w in range(18,25)},
                   eligible_bits=M.packed_hex(eligible))
        print('flag input',row,flush=True)
        return row

    with ThreadPoolExecutor(max_workers=args.workers) as workers:
        return list(workers.map(batch,inputs))


def verify_full_panel(args,parent,candidate,inputs,receipt):
    if version('kickmix') != '1.0.0' or M.sha(Path(M.official.__file__)) != M.VERIFIER_SHA:
        raise ValueError('expected the pinned DQI verifier and KickMix 1.0.0')
    args.official_dir.mkdir(parents=True,exist_ok=True)
    digest = receipt['build']['sha256']
    salts = ('','notebook-verification') if args.both_salts else ('',)
    runtime = native.FoldedRuntime(args.engine,candidate,scored_only=True,fuse_gray=False)
    try:
        fast = native.FoldedRuntime(args.engine,candidate,scored_only=True,fuse_gray=True,extra_seams=True)
    except ValueError as exc:
        print('Classical acceleration unavailable:',exc,flush=True)
    else:
        s,m,a = M.official.validate_registers(candidate,M.SPEC)
        wires = M.km.array(s),M.km.array(m),a
        for (_,shot,seed,_), paired in zip(inputs,receipt['rows'],strict=True):
            actual = M.raw_batch(fast,candidate,wires,*shot,seed,capture_state=True)
            expected = paired['after']
            if any(actual[key] != expected[key] for key in
                   ('quantum_sha256','raw_phase_bits','input_sha256','error_bits','paid','mask')):
                print('Classical acceleration disagrees with regular native replay',flush=True)
                break
        else:
            runtime = fast
    print('Running the pinned verifier for',digest,flush=True)
    native.official_both(runtime,candidate,digest,args.official_dir,args.workers,salts,paid_limit=None)

    source = native.FoldedRuntime(args.engine,parent,scored_only=True,fuse_gray=False)
    parent_registers = M.official.validate_registers(parent,M.SPEC)
    candidate_registers = M.official.validate_registers(candidate,M.SPEC)
    def wire_arrays(registers):
        s,m,a = registers
        return M.km.array(s),M.km.array(m),a

    errors = []
    for salt in salts:
        label = 'notebook' if salt else 'default'
        for row in M.read_lines(args.official_dir/f'{label}.jsonl'):
            if not (row['value'] or row['phase']):
                continue
            shot = M.ordinary(int(row['sample_seed']))
            seed = int(row['measurement_seed'])
            old = M.raw_batch(source,parent,wire_arrays(parent_registers),*shot,seed,capture_state=True)
            new = M.raw_batch(runtime,candidate,wire_arrays(candidate_registers),*shot,seed,capture_state=True)
            assert all(row[k] == new[k] for k in ('value','phase','paid')) and old['input_sha256'] == new['input_sha256']
            before, after = (M.unpack_hex(r['error_bits']) for r in (old,new))
            errors.append(dict(salt=salt,start=row['start'],parent=old,candidate=new,
                               introduced=np.flatnonzero(after & ~before).tolist(),
                               inherited=np.flatnonzero(after & before).tolist()))
    M.json_write(args.official_dir/'error-comparison.json',errors)


def main(args):
    body_path = args.source/'reuse_build'/'parent_ledger_alias.kmb'
    seam,sorts = (args.source/x for x in ('seam_exact.kmb','sorts.tsv'))
    assert native.sha(body_path) == native.BODY_SHA and native.sha(seam) == native.SEAM_SHA
    assert json.loads((HERE/'affine-report.json').read_text())['parent_body_sha256'] == native.BODY_SHA
    tape = native.K(body_path)
    decoder = Decoder(tape)
    edits,projection_report,flag = projection_edits(decoder,None if args.flag_only else args.tensors,
                                                   ORIGINAL_BITS,args.flag_width)
    port,changes,affine_report = apply(decoder,HERE/'affine.bin',edits)
    print('physical body edits',projection_report,affine_report,flush=True)
    exact,partial = (native.projector(args.projector,seam,sorts,name,None) for name in ('exact','partial'))
    reset = tuple(map(int,(args.source/'reset_union.txt').read_text().split()))
    charts = native.chart_inputs(tape,exact,partial,reset)
    before = [part for i in range(4) for part in charts[f'projection{i}.kmb']] + charts['transform.kmb']
    if args.official_dir:
        before = [replace(piece,name='seam-partial') if piece.name == 'partial-seam' else piece for piece in before]
    after = charts['restore.kmb']
    original = native.Piece('body',native.columns(tape),False)
    cache = {}
    parent = native.Circuit(tape,before+[original]+after,cache)
    assert (len(parent),parent.stats.num_toffoli_like) == (ORIGINAL_INSTRUCTIONS,ORIGINAL_PAID)
    parent_sha = native.tape_digest(parent,tape)
    assert parent_sha == native.BASE_SHA
    print('reconstructed exact four-chart parent',parent_sha,flush=True)
    sites = projection_report['multiplier_sites']
    extra_bits = 56 if sites else (24 if flag else 0)
    candidate = native.Circuit(tape,before+[port]+after,cache,width=ORIGINAL_BITS+extra_bits)
    assert sum(parent.stats.get(k,0) for k in ('HMR','R')) == sum(candidate.stats.get(k,0) for k in ('HMR','R'))
    digest = native.tape_digest(candidate,tape)
    build = dict(parent_sha256=parent_sha,sha256=digest,qubits=candidate.num_qubits,
                 classical_bits=candidate.num_bits,instructions=len(candidate),static_paid=candidate.stats.num_toffoli_like,
                 original_instructions=len(parent),original_static_paid=parent.stats.num_toffoli_like,
                 collision_bound=len(sites)*2**-22+(2**-args.flag_width if flag else 0),
                 **projection_report,**affine_report)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    M.json_write(args.output.with_suffix('.build.json'),build)
    print(json.dumps(build),flush=True)
    if args.delta:
        receipt = json.loads(args.output.read_text(encoding='utf-8'))
        if receipt['build'] != build or not all(row['identical_outputs'] for row in receipt['rows']):
            raise ValueError('the delta candidate differs from the verified result')
        write_delta(args.delta,parent,tape,before,decoder,changes,candidate,receipt,args.source.resolve().parents[1]/'hmr')
        return
    inputs = list(comparisons(args.reference,args.extended))
    rows = evaluate(args,parent,candidate,inputs)
    paid_after = sum(r['after']['paid'] for r in rows[:2])/512
    record = dict(build=build,paired_ordinary_shots=512,reference_mean=ORIGINAL_MEAN,
                  candidate_mean=paid_after,saved_paid_per_shot=ORIGINAL_MEAN-paid_after,
                  meets_paid_target=paid_after < ORIGINAL_MEAN,
                  new_errors=sum(len(r['new_error_lanes']) for r in rows),rows=rows)
    M.json_write(args.output,record)
    print(json.dumps({k:v for k,v in record.items() if k not in ('rows','build')}),flush=True)
    if args.probe_flag:
        M.json_write(args.output.with_suffix('.flag-inputs.json'),probe_flag(args,tape,decoder,before,cache,flag,inputs))
    if args.official_dir:
        verify_full_panel(args,parent,candidate,inputs,record)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source','tensors','projector','engine','reference','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--flag-width',type=int,choices=range(3,25))
    parser.add_argument('--flag-only',action='store_true',help='keep the original multiplier phases')
    parser.add_argument('--probe-flag',action='store_true',help='count nonzero flag inputs before projection')
    parser.add_argument('--extended',action='store_true')
    parser.add_argument('--delta',type=Path,help='package a previously measured candidate')
    parser.add_argument('--official-dir',type=Path,help='run the pinned 102,400-shot verifier locally')
    parser.add_argument('--both-salts',action='store_true',help='also run the notebook-verification salt')
    args = parser.parse_args()
    if (args.flag_only or args.probe_flag) and args.flag_width is None:
        parser.error('--flag-only and --probe-flag require --flag-width')
    main(args)
