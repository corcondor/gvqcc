"""Remove proven classical no-ops from the full 6c58e9ba decoder."""

import argparse
import hashlib
from importlib.metadata import version
from io import BytesIO
import json
import mmap
from pathlib import Path
import struct
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
import zstandard as zstd

from compact_charts import (
    BIT_LIMIT, FAST, GRAY_CHANGE, MASK_BITS, OP_LIMIT, PARENT, PARENT_FILE, STOCK,
    Builder, Circuit, FoldedRuntime, Piece, benchmark, measure, official_both, read_parent, tape_digest,
)


REVISION = '488d756ec782ba5074c08a4d24abee34edb92b9b'
REMOTE = (f'https://raw.githubusercontent.com/corcondor/gvqcc/{REVISION}/'
          'research/dqi900-paid-reduction-20261210/')
TARGET = '6c58e9ba4334e6603bf63fee1f55c0abde03448d22675df3a0961328cd2f5e35'
DELTA_HASH = 'a52278ae91feef2f87ac366130613762e274c82213b1955e43e54d0374b6e510'
GUARD = '1b924188b2df2eb8de5707c3bb4c6a88d752a1a352d828597fcc2d04487eac3b'
GUARD_DELTA_HASH = '2b159a777ccb5a924932320fd1f2654cb6ad101a00458401d965238a3987b963'
TRANSPORT_BOUNDS = (32_648_677, 32_828_934)
SPLICE = struct.Struct('<QQQ')
CHECK_KEYS = ('input_sha256', 'measurement_seed', 'quantum_sha256', 'raw_phase_bits',
              'value_bits', 'error_bits', 'syndrome', 'ancilla', 'mask', 'value', 'phase', 'paid')


def remote(path):
    with urlopen(REMOTE + path, timeout=30) as response:
        return response.read()


def read_delta(data, checksum, expected):
    if hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError('Unexpected reconstruction delta')
    records = []
    with ZipFile(BytesIO(data)) as archive:
        metadata = json.loads(archive.read('manifest.json'))
        if (metadata['parent_sha256'], metadata['sha256']) != (PARENT, expected):
            raise ValueError('Wrong delta lineage')
        for tag in range(1,10):
            spans = []
            with archive.open(f'plane-{tag}.bin') as patch:
                while packed := patch.read(SPLICE.size):
                    first, stop, length = SPLICE.unpack(packed)
                    payload = patch.read(length)
                    if len(payload) != length:
                        raise ValueError('Truncated gate splice')
                    spans.append((first,stop,payload))
            records.append(spans)
    return metadata, records


def patch_body(raw, start, records):
    edits = []
    growth = 0
    last = 0
    for first, stop, new in records:
        first -= start
        stop -= start
        if not last <= first <= stop <= len(raw):
            raise ValueError('The delta must stay in the verified decoder body')
        edits.append((first, stop, new))
        growth += len(new) - (stop-first)
        last = stop
    if not edits:
        return raw
    output = mmap.mmap(-1, len(raw) + growth)
    offset = previous = 0
    for first, stop, new in edits:
        count = first-previous
        output[offset:offset+count] = raw[previous:first]
        offset += count
        output[offset:offset+len(new)] = new
        offset += len(new)
        previous = stop
    output[offset:] = raw[previous:]
    return memoryview(output)


def patched_circuit(builder, original, records, bits):
    index = next(i for i,piece in enumerate(original.pieces) if piece is builder.body)
    starts = [sum(p.sizes[k] for p in original.pieces[:index]) for k in range(9)]
    planes = tuple(patch_body(raw,start,patch) for raw,start,patch in zip(builder.body.planes,starts,records,strict=True))
    body = Piece('corrected decoder', planes, False)
    pieces = list(original.pieces)
    pieces[index] = body
    return Circuit(builder.tape, pieces, {}, bits)


def verified_delta(builder, original, manifest, records):
    circuit = patched_circuit(builder, original, records, manifest['classical_bits'])
    if (tape_digest(circuit,builder.tape) != manifest['sha256'] or
        len(circuit) != manifest['instructions'] or
        circuit.counts.num_toffoli_like != manifest['static_paid']):
        raise ValueError(f"Could not reproduce the measured {manifest['sha256'][:8]} KMB")
    return circuit


def merge_transfer(builder, original, transport, guarded):
    pc = 0
    for part in original.pieces:
        if part is builder.body:
            break
        pc += part.sizes[0]
    begin, end = (pc+offset for offset in TRANSPORT_BOUNDS)
    geometry = builder.tape.geometry((begin,end))
    added = []
    for records, low, high in zip(transport,geometry[begin],geometry[end],strict=True):
        selected = []
        for start, stop, payload in records:
            if low <= start <= stop <= high:
                selected.append((start,stop,payload))
            elif start < high and stop > low:
                raise ValueError('A transfer splice straddles the physical window')
        added.append(selected)
    if len(added[0]) != 132 or sum(len(data)-(b-a) for a,b,data in added[0]) != -84:
        raise ValueError('The isolated transport does not match the verified patch geometry')
    combined = []
    for phase, measure_edits in zip(guarded,added,strict=True):
        if any(a==u or (a<v and u<b) for a,b,_ in phase for u,v,_ in measure_edits):
            raise ValueError('The phase and measurement patches overlap')
        combined.append(sorted(phase+measure_edits,key=lambda r:r[0]))
    return combined


def unnecessary_resets(builder):
    """Find reset bits overwritten by an unconditional store before any access."""
    seam = builder.exact
    ops = np.frombuffer(seam.planes[0], np.uint8)
    targets = np.frombuffer(seam.planes[7], '<u4')
    controls = np.frombuffer(seam.planes[8], '<u4')
    first = np.full(builder.tape.num_bits, len(ops), dtype=np.int32)
    stores = first.copy()
    depth = m = c = 0
    reset = np.frombuffer(builder.reset.planes[7], '<u4')
    for start in range(0, len(ops), 1 << 19):
        v = ops[start:start+(1 << 19)]
        writes, reads = np.flatnonzero(v & 64), np.flatnonzero(v & 128)
        mv, cv = targets[m:m+len(writes)], controls[c:c+len(reads)] & 0x7fffffff
        np.minimum.at(first, mv, writes+start)
        np.minimum.at(first, cv, reads+start)
        scopes = np.cumsum((v == 129).astype(np.int32)-(v == 1), dtype=np.int32) + depth
        unconditional = (scopes[writes] == 0) & ((v[writes] == 64) | (v[writes] == 65))
        np.minimum.at(stores, mv[unconditional], writes[unconditional]+start)
        depth = int(scopes[-1])
        m += len(writes)
        c += len(reads)
    if depth or m != len(targets) or c != len(controls):
        raise ValueError('Could not account for the full projection access order')
    omit = (first[reset] == stores[reset]) & (first[reset] < len(ops))
    if len(reset) != builder.reset.sizes[0] or not np.all(np.frombuffer(builder.reset.planes[0], np.uint8) == 64):
        raise ValueError('Unexpected chart reset program')
    keep = memoryview(reset[~omit]).cast('B')
    reset = Piece('reset live workspace', (bytes([64]) * (len(keep)//4), *builder.reset.planes[1:7], keep, b''), True)
    return reset, int(omit.sum())


def remove_column(plane, dtype, width, removed):
    rows = np.frombuffer(plane, dtype).reshape(-1,width)
    out = rows.reshape(-1)
    for start in range(0, len(rows), 2048):
        current = rows[start:start+2048]
        short = np.empty((len(current), width-1), dtype=dtype)
        short[:, :removed] = current[:, :removed]
        short[:, removed:] = current[:, removed+1:]
        begin = start*(width-1)
        out[begin:begin+short.size] = short.ravel()
    return plane[:len(rows)*(width-1)*np.dtype(dtype).itemsize]


def compact_sorts(builder):
    pieces = []
    previous = builder.begin
    count_total = 0
    for start, stop, count in builder.ranges:
        begin = start + GRAY_CHANGE
        end = stop - GRAY_CHANGE - 74
        pieces.append(builder.span('classical prefix', previous, begin))
        group = builder.span('comparators', begin, end)
        ops = np.frombuffer(group.planes[0], np.uint8).reshape(count-1, 63)
        m = np.frombuffer(group.planes[7], '<u4').reshape(count-1, 61)
        c = np.frombuffer(group.planes[8], '<u4').reshape(count-1, 61)
        if (not np.all(ops[:, :4] == (64,194,192,194)) or not np.all(m[:,0] == m[:,2]) or
            not np.all(m[:,0] != m[:,1]) or not np.all(c[:,1] == m[:,1])):
            raise ValueError('First Gray digit does not start with a dead conditional reset')
        # The conditions have no entry for the unconditional first instruction.
        op = remove_column(group.planes[0], np.uint8, 63, 2)
        targets = remove_column(group.planes[7], '<u4', 61, 2)
        conditions = remove_column(group.planes[8], '<u4', 61, 1)
        pieces.append(Piece('short Gray comparators', (op,*group.planes[1:7],targets,conditions), True))
        pieces.append(builder.span('classical suffix', end, stop))
        previous = stop
        count_total += count-1
    pieces.append(builder.span('classical remainder', previous, builder.begin+builder.exact.sizes[0]))
    return pieces, count_total


def compact(builder, reference):
    init = reference.pieces[1]
    portable = np.arange(MASK_BITS, dtype='<u4')
    if (not np.all(np.frombuffer(init.planes[0], np.uint8).reshape(-1,2) == (64,194)) or
        not np.array_equal(np.frombuffer(init.planes[7], '<u4'), np.repeat(portable,2)) or
        not np.array_equal(np.frombuffer(init.planes[8], '<u4'), portable+MASK_BITS) or
        not np.array_equal(np.frombuffer(builder.copy.planes[7], '<u4'), portable+MASK_BITS) or
        not np.array_equal(np.frombuffer(builder.copy.planes[8], '<u4'), portable)):
        raise ValueError('The identity projection does not load the original public mask')
    reset, dead_resets = unnecessary_resets(builder)
    seams, comparators = compact_sorts(builder)
    pieces = []
    examined = 0
    for part in reference.pieces:
        if part is init:
            continue
        if part is builder.exact:
            pieces.extend(seams)
            examined += 1
        elif part is builder.reset:
            pieces.append(reset)
        else:
            pieces.append(part)
    circuit = Circuit(builder.tape, pieces, {}, reference.num_bits)
    removal = dict(gray_reset=examined*comparators, overwritten_workspace=dead_resets, identity_reload=init.sizes[0])
    if (len(reference)-len(circuit) != sum(removal.values()) or len(circuit)>OP_LIMIT or
        circuit.num_bits>BIT_LIMIT or circuit.counts.num_toffoli_like != reference.counts.num_toffoli_like):
        raise ValueError('Unexpected resource change')
    return circuit, removal


def cases_for(published):
    cases = []
    for row in published:
        label = dict(panel=row['panel'])
        if 'sample_seed' in row:
            label['sample_seed'] = row['sample_seed']
            shot = measure.ordinary(int(row['sample_seed']))
        else:
            label['batch'] = row['batch']
            shot = measure.forced(row['batch'])[:3]
        cases.append((label,shot,int(row['measurement_seed'])))
    return cases


def check_rows(actual, expected):
    for current, reference in zip(actual,expected,strict=True):
        for key in CHECK_KEYS:
            if current[key] != reference[key]:
                raise ValueError(f"Output differs in {key} on {current['panel']}")


def differences(before,after):
    rows = []
    for a,b in zip(before,after,strict=True):
        if (a['input_sha256'],a['measurement_seed']) != (b['input_sha256'],b['measurement_seed']):
            raise ValueError('The comparison inputs or measurement seeds changed')
        old, new = (measure.unpack_hex(r['error_bits']) for r in (a,b))
        rows.append(dict(panel=b['panel'],sample_seed=b.get('sample_seed'),batch=b.get('batch'),
                         paid_change=(b['paid']-a['paid'])/256,
                         introduced=np.flatnonzero(new&~old).tolist(),
                         corrected=np.flatnonzero(old&~new).tolist()))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--parent',type=Path,default=PARENT_FILE)
    cli.add_argument('--output',type=Path,required=True)
    cli.add_argument('--kmb',type=Path)
    cli.add_argument('--workers',type=int,default=4)
    cli.add_argument('--phase-guard',action='store_true')
    cli.add_argument('--official-dir',type=Path)
    args = cli.parse_args()
    if version('kickmix') != '1.0.0' or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError('Unexpected KickMix or DQI verifier')
    delta = remote('deltas/GVQCC_900Q_exact_transport_delta.zip')
    published = json.loads(remote('receipts/measurement-transfer-6c58e9ba/paired.json'))['after']
    cases = cases_for(published)
    builder = Builder(read_parent(args.parent))
    original = builder.circuit((0,-1),(4096,4096))
    if tape_digest(original,builder.tape) != PARENT:
        raise ValueError('Failed to reproduce the pinned original KMB')
    manifest, records = read_delta(delta,DELTA_HASH,TARGET)
    reference = verified_delta(builder,original,manifest,records)
    print('Recovered measured full transfer KMB', TARGET, len(reference), flush=True)
    before = benchmark(reference, STOCK, cases, args.workers)
    check_rows(before['rows'],published)
    print('Baseline fixed and stress outputs match the pinned measurements', flush=True)
    previous_ops = len(reference)
    if args.phase_guard:
        del reference
        packed = remote('deltas/GVQCC_900Q_guarded_projection_17_delta.zip')
        guarded, phase_records = read_delta(packed,GUARD_DELTA_HASH,GUARD)
        phase_parent = verified_delta(builder,original,guarded,phase_records)
        del phase_parent
        combined = merge_transfer(builder,original,records,phase_records)
        reference = patched_circuit(builder,original,combined,guarded['classical_bits'])
        if len(reference) != guarded['instructions']-84 or reference.counts.num_toffoli_like != guarded['static_paid']-24:
            raise ValueError('Combined KMB has unexpected transport or phase resources')
        print('Combined exact transfer with the existing 17-degree phase projection', flush=True)
    circuit, removed = compact(builder,reference)
    digest = tape_digest(circuit,builder.tape)
    print('New full KMB', digest, len(circuit), removed, flush=True)
    after = benchmark(circuit, STOCK, cases, args.workers)
    if not args.phase_guard:
        check_rows(after['rows'],before['rows'])
        for a,b in zip(after['rows'],before['rows'],strict=True):
            if any(a['counts'].get(k,0) != b['counts'].get(k,0) for k in ('CCX','CCZ','CSWAP','HMR')):
                raise ValueError('Quantum execution counters changed')
    paired = differences(before['rows'],after['rows'])
    fixed = [r for r in after['rows'] if r['panel'] == 'paired ordinary']
    stress = [r for r in after['rows'] if r['panel'] == 'forced stress']
    def stats(rows):
        n = 256*len(rows)
        return dict(shots=n,paid=sum(r['paid'] for r in rows)/n,
                    errors={k:sum(r[k] for r in rows) for k in ('value','phase','ancilla','mask')})
    result = dict(parent=TARGET,sha256=digest,qubits=circuit.num_qubits,bits=circuit.num_bits,
                  instructions=len(circuit),prior_instructions=previous_ops,op_limit=OP_LIMIT,
                  removed=removed,fixed=stats(fixed),stress=stats(stress),before=before,after=after,
                  phase_guard=GUARD if args.phase_guard else None,paired=paired)
    args.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('Full Native', json.dumps({k:result[k] for k in ('fixed','stress')}), flush=True)
    if args.kmb:
        path = args.kmb
        if path.exists():
            raise FileExistsError(path)
        pending = path.with_suffix(path.suffix+'.partial')
        with pending.open('xb') as fh:
            try:
                options = zstd.ZstdCompressionParameters.from_level(5, window_log=29, enable_ldm=True)
                with zstd.ZstdCompressor(compression_params=options).stream_writer(fh,closefd=False) as stream:
                    circuit.serialize(builder.tape,stream.write)
                fh.close()
                with pending.open('rb') as stored, zstd.ZstdDecompressor(max_window_size=1<<30).stream_reader(stored) as raw:
                    if hashlib.file_digest(raw,'sha256').hexdigest() != digest:
                        raise ValueError('Saved KMB differs from the measured full circuit')
                pending.rename(path)
            finally:
                fh.close()
                if pending.exists():
                    pending.unlink()
    if args.official_dir and not any(row['introduced'] for row in paired):
        args.official_dir.mkdir(parents=True,exist_ok=True)
        runtime = FoldedRuntime(FAST,circuit,scored_only=True,fuse_gray=False)
        official_both(runtime,circuit,digest,args.official_dir,args.workers,('', 'notebook-verification'),paid_limit=None)


if __name__ == '__main__':
    main()
