"""Build full 900Q circuits with compact public-mask sort networks."""

import argparse
import hashlib
from importlib.metadata import version
import json
import mmap
from pathlib import Path
import re
import struct
import sys
from zipfile import ZipFile

import numpy as np
import zstandard as zstd


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PRIOR = ROOT.with_name('referenced-chatgpt-conversation-this-is-an')
WORK = PRIOR / 'work'
sys.path[:0] = [str(p) for p in (WORK/'fda-paid', WORK/'dqi-315072/rebase',
                               WORK/'dqi-315072', ROOT/'work/guarded-uncompute/prior')]

from audit_basis import Tape
from paired_projection import BIT_LIMIT, OP_LIMIT, Chart, evaluate
import measure
from replay659 import Circuit, FoldedRuntime, Ops, Piece, official_both, small, tape_digest


PARENT = '7c92559ac62607158deeb4c92766d4eaf6bb28001fa8a74f1c5bda6abdc986bd'
PARENT_FILE = PRIOR/'outputs/GVQCC_900Q_7c92559a.kmb.zst'
SORT_SOURCE = PRIOR/'outputs/GVQCC_900Q_power_conjugate_source_and_receipts.zip'
LAYOUT = WORK/'fda-paid/compact659-selected/two.log'
HISTORY = WORK/'fda-paid/nine-chart-comparison.json'
FAST = WORK/'fda-paid/native_multichart_gray.dll'
STOCK = WORK/'dqi-315072/native_gray.dll'
MASK_BITS = 49140
WORDS = 4024
GRAY_CHANGE = WORDS * 11
CHARTS = (0, 1, -1, 137, 7, 777, -2, (-2, 7), (-2, 777))
PROFILES = {
    'four': (CHARTS[:4], (128,)*4),
    'five': (CHARTS[:5], (64,)*5),
    'six': (CHARTS[:6], (32,)*6),
    'nine': (CHARTS, (2,)*9),
    'three': ((0, -1, 1), (4096, 128, 128)),
    'winner': (CHARTS[:5], (2, 2, 0, 0, 0), True),
}


def seam_marks():
    return tuple(map(int, re.findall(r'^seam \d+ [BE] (\d+) ', LAYOUT.read_text(encoding='ascii'), re.M)))


class Column:
    def __init__(self, left, right, end_of_gap):
        self.left, self.right, self.end_of_gap = left, right, end_of_gap

    def __getitem__(self, part):
        if part.stop <= len(self.left):
            return self.left[part]
        if part.start >= self.end_of_gap:
            return self.right[part.start-self.end_of_gap:part.stop-self.end_of_gap]
        raise ValueError('Requested bytes in the redundant second projection')


class Metadata:
    def __init__(self, prefix, trailing):
        self.prefix, self.trailing = prefix, trailing

    def __getitem__(self, part):
        start = part.start or 0
        if part.stop <= len(self.prefix):
            return self.prefix[part]
        return self.trailing[start]


def read_parent(path):
    digest = hashlib.sha256()
    offset = 0
    tape = Tape.__new__(Tape)
    tape.reg, tape.sections, tape.planes = {}, [], {}
    repeated = seam_marks()[2:]
    trailing = {}
    with path.open('rb') as handle, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(handle) as reader:
        def read(count, dest=None):
            nonlocal offset
            for at in range(0, count, 4 << 20):
                size = min(4 << 20, count-at)
                block = reader.read(size)
                if len(block) != size:
                    raise EOFError('Truncated parent KMB')
                digest.update(block)
                if dest is not None:
                    dest[at:at+size] = block
            offset += count

        def packet(count):
            data = bytearray(count)
            read(count, data)
            return data

        prefix = packet(104)
        tape.header = struct.unpack('<16s4I9Q', prefix)
        tape.h = tape.header[1:]
        for expected in [0]*tape.header[4] + list(range(1,12)):
            frame = packet(16)
            tag, size = struct.unpack('<QQ', frame)
            tape.sections.append((tag, offset, size))
            if tag != expected:
                raise ValueError('Unexpected parent packet sequence')
            if tag == 0:
                data = packet(size)
                name_size, width = struct.unpack_from('<II', data)
                name = data[8:8+name_size].decode()
                tape.reg[name] = struct.unpack_from(f'<{width}I', data, 8+name_size)
                prefix.extend(frame)
                prefix.extend(data)
            elif 1 <= tag <= 9:
                if tag in (8,9):
                    start, end = (geometry[pc][tag-1] for pc in repeated)
                else:
                    start = end = size
                left = mmap.mmap(-1, start) if start else b''
                right = mmap.mmap(-1, size-end) if size>end else b''
                read(start, left)
                read(end-start)
                read(size-end, right)
                tape.planes[tag] = (memoryview(left) if start == end else
                                     Column(memoryview(left), memoryview(right), end))
                if tag == 1:
                    tape.ops = np.frombuffer(left, np.uint8)
                    geometry = tape.geometry(repeated)
            else:
                start = offset
                trailing[start] = packet(size)
        if reader.read(1):
            raise ValueError('Trailing data in parent KMB')
    if digest.hexdigest() != PARENT:
        raise ValueError('Unexpected full parent KMB')
    tape.m = Metadata(prefix, trailing)
    return tape


def projection_rows(chart):
    rows = [None] * MASK_BITS
    for word, (dst, coefficients) in enumerate(zip(chart.permutation, chart.coefficients, strict=True)):
        for b, mask in enumerate(coefficients):
            rows[12*dst+b] = tuple(12*word+i+MASK_BITS for i in range(12) if mask >> i & 1)
    return rows


class Builder:
    def __init__(self, tape):
        self.tape = tape
        self.variants = {}
        self.begin, end, b2, e2 = seam_marks()
        with ZipFile(SORT_SOURCE) as source:
            old = [tuple(map(int, line.split()[1:4])) for line in source.read('sorts.tsv').decode().splitlines()]
        self.ranges = []
        relative = 0
        for a, b, n in old:
            start = self.begin + a + relative
            stop = start + 2*GRAY_CHANGE + 63*(n-1) + 74
            self.ranges.append((start, stop, n))
            relative += (stop-start) - (b-a)

        q = lambda x: [i & 0x7fffffff for i in x]
        masks = [tape.reg[f'E{i}'] for i in range(4095)]
        assert [b for word in masks for b in word] == list(range(MASK_BITS))
        syndrome = [q(tape.reg[f'S{i}']) for i in range(70)]
        self.charts = {}
        for key in CHARTS:
            mode = 'reciprocal' if key == -1 else 'frobenius' if key == -2 or isinstance(key, tuple) else 'shift'
            chart = Chart(mode, max(key, 0) if isinstance(key, int) else 0, masks, syndrome)
            if isinstance(key, tuple):
                shift = Chart('shift', key[1], masks, syndrome)
                chart.permutation = [shift.permutation[i] for i in chart.permutation]
                chart.quantum = chart.quantum + shift.quantum
            self.charts[key] = (chart.quantum, projection_rows(chart))

        rank_end = end + 1 + int(np.flatnonzero(tape.ops[end+1:end+8400] != 194)[0])
        reciprocal_size = MASK_BITS + sum(map(len, self.charts[-1][1]))
        reset_end = b2 - reciprocal_size
        if not np.all(tape.ops[rank_end:reset_end] == 64):
            raise ValueError('Unrecognized projection resets')
        body_start = e2 + 410342
        body_end = len(tape.ops) - 98704
        cut_restore = len(tape.ops) - 2*MASK_BITS
        cuts = {0, MASK_BITS, self.begin, end, b2, e2, rank_end, reset_end, body_start, body_end,
                cut_restore, len(tape.ops)}
        for a, b, _ in self.ranges:
            cuts.update((a, a+GRAY_CHANGE, b-GRAY_CHANGE-74, b-74, b))
        self.geometry = tape.geometry(cuts)
        rank = self.span('initial selection', end, rank_end)
        targets, controls = (np.frombuffer(rank.planes[i], '<u4').tolist() for i in (7, 8))
        self.first_flag = targets[0]
        self.pairs = tuple(zip(targets[1:], controls, strict=True))
        if len(self.pairs) < 12 or self.first_flag + 5 != tape.num_bits:
            raise ValueError('Unrecognized chart selection registers')
        self.save_first = rank
        self.reset = self.span('reset workspace', rank_end, reset_end)
        self.copy = self.span('save public mask', 0, MASK_BITS)
        self.exact = self.span('seam', self.begin, end)
        self.body = self.span('decoder', body_start, body_end, False)
        self.restore_mask = self.span('restore public mask', cut_restore, len(tape.ops))

    def span(self, name, begin, end, classical=True):
        return Piece(name, tuple(self.tape.planes[i][a:b] for i, (a,b) in enumerate(
            zip(self.geometry[begin], self.geometry[end], strict=True), 1)), classical)

    def sort_network(self, block):
        if block == 4096:
            return [self.exact]
        if block in self.variants:
            return self.variants[block]
        if block == 0:
            boundaries = [(self.begin, self.ranges[0][0])]
            boundaries += [(left[1], right[0]) for left, right in zip(self.ranges, self.ranges[1:])]
            boundaries.append((self.ranges[-1][1], self.begin + self.exact.sizes[0]))
            pieces = [self.span('unordered projection', begin, end) for begin, end in boundaries]
            self.variants[block] = pieces
            return pieces
        if block < 2 or block > 4096 or block & (block - 1):
            raise ValueError('A sort block must be a power of two')
        pieces = []
        previous = self.begin
        for start, stop, count in self.ranges:
            middle = start + GRAY_CHANGE
            tail = stop - GRAY_CHANGE - 74
            pieces.append(self.span('projection prefix', previous, middle))
            raw = self.span('sort', middle, tail)
            targets = np.frombuffer(raw.planes[7], '<u4').reshape(count-1, 61)
            conditions = np.frombuffer(raw.planes[8], '<u4').reshape(count-1, 61)
            representatives = np.frombuffer(self.span('gray', start, middle).planes[7], '<u4')[::11]
            word_of = np.full(self.tape.num_bits, -1, dtype=np.int32)
            word_of[representatives] = np.arange(WORDS)
            a, b = word_of[targets[:,37]], word_of[targets[:,1]]
            if np.any(a < 0) or np.any(b < 0):
                raise ValueError('Unexpected comparator operands')
            bucket_a, bucket_b = a//block, b//block
            cross = bucket_a != bucket_b
            index = np.arange(count-1)
            first_merge = np.full((WORDS+block-1)//block, count-1)
            np.minimum.at(first_merge, bucket_a[cross], index[cross])
            np.minimum.at(first_merge, bucket_b[cross], index[cross])
            keep = ~cross & (index < first_merge[bucket_a])
            blocks = np.frombuffer(raw.planes[0], np.uint8).reshape(count-1, 63)
            planes = (blocks[keep].ravel(), targets[keep].ravel(), conditions[keep].ravel())
            ops, m, c = (memoryview(p).cast('B') for p in planes)
            pieces.append(Piece('seam-part-comparators', (ops, *raw.planes[1:7], m, c), True))
            pieces.append(self.span('projection suffix', tail, stop))
            previous = stop
        pieces.append(self.span('projection remainder', previous, self.begin+len(self.exact.planes[0])))
        self.variants[block] = pieces
        return pieces

    def circuit(self, keys, blocks, exact_winner=False):
        if not keys:
            raise ValueError('At least one coordinate is required')
        extra_flags = max(0, len(keys)-2)
        flags = [self.first_flag, self.first_flag+1, *range(self.tape.num_bits,self.tape.num_bits+extra_flags)][:len(keys)]
        lt, eq, diff = self.first_flag+2, self.first_flag+3, self.first_flag+4
        body = [self.copy]
        charts = [self.charts[key] for key in keys]
        for index, (special, block, (_, rows)) in enumerate(zip(flags, blocks, charts, strict=True)):
            if index:
                body.append(self.reset)
            ops = Ops()
            for dst, sources in enumerate(rows):
                ops.set(dst)
                for src in sources:
                    ops.cx(src, dst)
            body.append(small('prepare chart', ops))
            body.extend(self.sort_network(block))
            if not index:
                body.append(self.save_first)
                continue
            ops = Ops()
            ops.set(lt)
            ops.set(eq, 1)
            for best, probe in self.pairs[:12][::-1]:
                ops.set(diff)
                ops.cx(probe, diff)
                ops.cx(best, diff)
                ops.push(eq)
                ops.push(diff)
                ops.op(193, m=lt, c=best)
                ops.set(eq)
                ops.pop()
                ops.pop()
            ops.push(lt)
            for flag in flags[:index]:
                ops.set(flag)
            ops.set(special, 1)
            for dst, src in self.pairs:
                ops.set(dst)
                ops.cx(src, dst)
            ops.pop()
            body.append(small('select chart', ops))

        ops = Ops()
        for dst in range(MASK_BITS):
            ops.set(dst)
        for flag, (_, rows) in zip(flags, charts, strict=True):
            ops.push(flag)
            for dst, sources in enumerate(rows):
                for src in sources:
                    ops.cx(src, dst)
            ops.pop()
        body.append(small('select public mask', ops))
        if exact_winner:
            body.extend((self.reset, self.exact))
            ops = Ops()
            for dst, src in self.pairs[12:]:
                ops.set(dst)
                ops.cx(src, dst)
            body.append(small('store exact winner', ops))

        def transform(reverse):
            ops = Ops()
            for flag, (gates, _) in zip(flags, charts, strict=True):
                ops.push(flag)
                for code, a, b in reversed(gates) if reverse else gates:
                    ops.op(code, a, b)
                ops.pop()
            return small('syndrome basis', ops, False)

        body.extend((transform(False), self.body, transform(True), self.restore_mask))
        return Circuit(self.tape, body, {}, self.tape.num_bits+extra_flags)


def benchmark(circuit, engine, cases, workers):
    exact = any(section.name == 'seam' for section in circuit.sections)
    runtime = FoldedRuntime(engine, circuit, scored_only=engine == FAST, fuse_gray=exact,
                           extra_seams=exact)
    rows = evaluate(circuit, runtime, cases, measure, workers)
    shots = 256 * len(rows)
    return {'shots': shots, 'paid': sum(r['paid'] for r in rows)/shots,
            'errors': {k: sum(r[k] for r in rows) for k in ('value','phase','ancilla','mask')}, 'rows': rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent', type=Path, default=PARENT_FILE)
    parser.add_argument('--profile', choices=PROFILES, action='append')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--reproduce', choices=PROFILES)
    parser.add_argument('--kmb', type=Path)
    parser.add_argument('--official-dir', type=Path)
    args = parser.parse_args()
    if not args.profile and not args.reproduce:
        parser.error('Choose profiles to benchmark or one measured profile to reproduce')
    if version('kickmix') != '1.0.0' or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError('Unexpected KickMix or DQI verifier')
    tape = read_parent(args.parent)
    builder = Builder(tape)
    reference = builder.circuit((0,-1), (4096,4096))
    if tape_digest(reference, tape) != PARENT:
        raise ValueError('The exact projection and decoder failed to reproduce the pinned parent')
    print('Parent KMB reproduced byte for byte', PARENT, flush=True)
    del reference
    if args.reproduce:
        known = json.loads(args.output.read_text(encoding='utf-8'))[args.reproduce]['build']
        circuit = builder.circuit(*PROFILES[args.reproduce])
        digest = tape_digest(circuit, tape)
        if digest != known['sha256'] or len(circuit) > OP_LIMIT or circuit.num_bits > BIT_LIMIT:
            raise ValueError('The reproduced KMB differs from the measured circuit')
        print('Verified full candidate', digest, len(circuit), flush=True)
        if args.kmb:
            if args.kmb.exists():
                raise FileExistsError(args.kmb)
            pending = args.kmb.with_suffix(args.kmb.suffix + '.partial')
            with pending.open('xb') as output:
                try:
                    compressor = zstd.ZstdCompressor(level=5)
                    with compressor.stream_writer(output, closefd=False) as writer:
                        circuit.serialize(tape, writer.write)
                    output.close()
                    with pending.open('rb') as packed, zstd.ZstdDecompressor().stream_reader(packed) as raw:
                        if hashlib.file_digest(raw, 'sha256').hexdigest() != digest:
                            raise ValueError('The compressed output does not match the measured full KMB')
                    pending.rename(args.kmb)
                finally:
                    output.close()
                    if pending.exists():
                        pending.unlink()
        if args.official_dir:
            args.official_dir.mkdir(parents=True, exist_ok=True)
            has_full_sort = any(section.name == 'seam' for section in circuit.sections)
            runtime = FoldedRuntime(FAST, circuit, scored_only=True, fuse_gray=has_full_sort,
                                   extra_seams=has_full_sort)
            official_both(runtime, circuit, digest, args.official_dir, args.workers,
                          ('', 'notebook-verification'), paid_limit=None)
        return
    history = json.loads(HISTORY.read_text(encoding='utf-8'))
    fixed = [(dict(panel='fixed 315k benchmark', sample_seed=str(row['sample_seed'])),
              measure.ordinary(int(row['sample_seed'])), int(row['nine']['measurement_seed'])) for row in history['pairs']]
    development = [(dict(panel='independent ordinary', sample_seed=str(seed)), measure.ordinary(seed), 104729)
                   for seed in (202612110013,202612110061,202612110093,202612110123)]
    result = {}
    for profile in args.profile:
        spec = PROFILES[profile]
        keys, blocks = spec[:2]
        circuit = builder.circuit(*spec)
        build = dict(instructions=len(circuit), bits=circuit.num_bits, width=circuit.num_qubits,
                     charts=keys, block_sizes=blocks, exact_winner=len(spec)>2,
                     static_paid=circuit.counts.num_toffoli_like)
        print(profile, json.dumps(build), flush=True)
        if len(circuit) > OP_LIMIT or circuit.num_bits > BIT_LIMIT:
            continue
        build['sha256'] = tape_digest(circuit, tape)
        print('Full KMB', build['sha256'], flush=True)
        result[profile] = dict(build=build)
        args.output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
        result[profile]['development'] = benchmark(circuit, FAST, development, args.workers)
        args.output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
        seen = result[profile]['development']
        print(profile, 'development', seen['paid'], seen['errors'], flush=True)
        del circuit
        builder.variants.clear()
    if not result:
        raise RuntimeError('No full circuit fitted the geometry')
    winner = min(result, key=lambda name: (sum(result[name]['development']['errors'].values()),
                                          result[name]['development']['paid']))
    circuit = builder.circuit(*PROFILES[winner])
    assert tape_digest(circuit, tape) == result[winner]['build']['sha256']
    measured = benchmark(circuit, STOCK, fixed, args.workers)
    for actual, prior in zip(measured['rows'], history['pairs'], strict=True):
        ref = prior['capped']
        assert actual['input_sha256'] == ref['input_sha256'] and str(actual['measurement_seed']) == str(ref['measurement_seed'])
    result[winner]['fixed'] = measured
    result[winner]['selected'] = True
    args.output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(winner, 'fixed Native', measured['paid'], measured['errors'], flush=True)


if __name__ == '__main__':
    main()
