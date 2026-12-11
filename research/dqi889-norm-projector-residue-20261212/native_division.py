"""Compile and replay in-place monic division on captured norm-projector operands."""

import argparse
from collections import defaultdict
import hashlib
import importlib.util
import json
from pathlib import Path
import struct

import kickmix as km
import numpy as np
import zstandard as zstd


N = 35
QUBITS = 889
DIVIDEND = [12*i for i in range(N)]
DIVISOR = [420+12*i for i in range(N)]
SCRATCH = (840, 852)
CUT = struct.Struct('<IBB105H')


def load_emitter(path):
    spec = importlib.util.spec_from_file_location('streamed_cyclic_phase', path)
    emitter = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(emitter)
    return emitter


def write_circuit(tape, path):
    names = [(b'E', range(420)), (b'B', range(420, 840))]
    with path.open('wb') as f:
        f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'))
        f.write(struct.pack('<4I9Q', 2, QUBITS, 0, len(names),
                            len(tape.ops), len(tape.a[2]), len(tape.a[5]), len(tape.a[7]),
                            0, 0, 0, 0, 0))
        for name, wires in names:
            body = struct.pack('<2I', len(name), len(wires)) + name
            body += struct.pack(f'<{len(wires)}I', *(q | 0x80000000 for q in wires))
            f.write(struct.pack('<2Q', 0, len(body)))
            f.write(body)
        f.write(struct.pack('<2Q', 1, len(tape.ops)))
        f.write(tape.ops)
        for i in range(2, 10):
            f.write(struct.pack('<2Q', i, 4*len(tape.a[i])))
            f.write(tape.a[i].tobytes())
        f.write(struct.pack('<2Q', 10, 0))
        f.write(struct.pack('<3Q', 11, 8, 0))


class Division:
    def __init__(self, emitter, degree, blocked):
        self.emitter = emitter
        self.tape = emitter.Tape()
        self.degree = degree
        self.blocked = blocked

    def accumulate(self, left, right, outputs):
        """XOR selected convolution coefficients into disjoint destination words."""
        assert len(set(left + right + list(outputs.values()))) == len(left) + len(right) + len(outputs)
        ranks = [(a, b, outputs[i+j]) for i, a in enumerate(left) for j, b in enumerate(right) if i+j in outputs]
        points = len(left)+len(right)-1
        if not self.blocked or len(ranks) <= points:
            for a, b, out in ranks:
                self.tape.mult(a, b, out)
            return
        e = self.emitter
        for node, row in enumerate(e.lagrange(points)):
            for bank, target in zip((left, right), SCRATCH, strict=True):
                for i, word in enumerate(bank):
                    self.tape.linear(word, target, e.power(node, i))
            for a, b, out in e.RANK42:
                wires = [wire for coef, word in outputs.items() for wire in e.bits(word, e.mul(row[coef], out))]
                self.tape.term(e.bits(SCRATCH[0], a), e.bits(SCRATCH[1], b), wires)
            for bank, target in zip((left, right), SCRATCH, strict=True):
                for i, word in enumerate(bank):
                    self.tape.linear(word, target, e.power(node, i))

    def solve_quotient(self, words, divisor, undo):
        if len(words) <= 1:
            return
        if not self.blocked or len(words) <= 5:
            pairs = [(words[i], divisor[d-1], words[i+d]) for i in range(len(words))
                     for d in range(1, min(len(divisor)+1, len(words)-i))]
            for a, b, target in (reversed(pairs) if undo else pairs):
                self.tape.mult(a, b, target)
            return
        mid = len(words)//2
        lower, upper = words[:mid], words[mid:]
        first, second = (upper, lower) if undo else (lower, upper)
        self.solve_quotient(first, divisor, undo)
        self.accumulate(lower, divisor[:len(words)-1], {i-1: words[i] for i in range(mid, len(words))})
        self.solve_quotient(second, divisor, undo)

    def divide(self, undo=False):
        d = self.degree
        if not self.blocked:
            pairs = [(DIVIDEND[i], DIVISOR[j], DIVIDEND[i-d+j])
                     for i in range(N-1, d-1, -1) for j in range(d)]
            for a, b, dest in (reversed(pairs) if undo else pairs):
                self.tape.mult(a, b, dest)
            return
        quotient = DIVIDEND[d:][::-1]
        divisor = DIVISOR[:d][::-1]
        outputs = {len(quotient)+i-1: word for i, word in enumerate(DIVIDEND[:d][::-1])}
        if not undo:
            self.solve_quotient(quotient, divisor, undo=False)
        self.accumulate(quotient, divisor, outputs)
        if undo:
            self.solve_quotient(quotient, divisor, undo=True)

    def split(self, undo=False):
        """For a valid idempotent, pack E/B and (1+E)/G into the same 35 words."""
        b = self.degree
        g = N-b
        if not undo:
            self.divide()
        else:
            self.solve_quotient(DIVIDEND[:b][::-1], DIVISOR[b:][::-1], undo=True)
        # Division released b zero remainder words. Store only the b upper
        # coefficients of B*u needed to obtain v; the constant +1 is below them.
        self.accumulate(DIVIDEND[b:], DIVISOR[:b], {g+i: DIVIDEND[i] for i in range(b-1)})
        for i in range(b):
            if 0 <= g+i-b < g:
                self.tape.linear(DIVIDEND[g+i], DIVIDEND[i])
        if not undo:
            self.solve_quotient(DIVIDEND[:b][::-1], DIVISOR[b:][::-1], undo=False)
        else:
            self.divide(undo=True)


def run_variant(emitter, folder, degree, label, packed, expected, shots, blocked, undo, pair=False):
    program = Division(emitter, degree, blocked)
    operation = program.split if pair else program.divide
    operation()
    if undo:
        operation(undo=True)
    program.tape.gate(16, QUBITS-1)
    program.tape.gate(16, QUBITS-1)
    stem = folder/f'{label}-{degree}'
    raw = stem.with_suffix('.kmb')
    write_circuit(program.tape, raw)
    original = raw.read_bytes()
    compressed = stem.with_suffix('.kmb.zst')
    compressed.write_bytes(zstd.ZstdCompressor(level=10).compress(original))
    if zstd.ZstdDecompressor().decompress(compressed.read_bytes()) != original:
        raise ValueError('compressed KMB does not match measured file')
    circuit = km.Circuit.from_file(str(raw), format='kmb')
    paid = len(program.tape.a[2])
    if circuit.num_qubits != QUBITS or len(circuit) != len(program.tape.ops):
        raise ValueError('serialized circuit dimensions differ')
    outcome = []
    nwords = len(packed)
    for seed in (37, 217):
        sim = km.Simulator(batch_size=nwords, seed=seed, counting_operations=True)
        sim.use_same_registers_as(circuit)
        qubits = km.array([km.q(i) for i in range(QUBITS)])
        sim.write_across_shots(qubits, packed.T.copy())
        sim.do(circuit)
        restored = sim.read_across_shots(qubits).T[:shots]
        errors = int(np.any(restored != expected[:shots], axis=1).sum())
        phase = int(sim.read_phase_flipped_across_shots()[:shots].sum())
        observed = sim.operation_statistics().num_toffoli_like
        if errors or phase or observed != paid*nwords:
            raise ValueError(f'{label} degree {degree} seed {seed}: {errors=}, {phase=}, {observed=}')
        outcome.append({'measurement_seed': seed, 'checked_shots': shots, 'state_errors': errors,
                        'phase_errors': phase, 'executed_paid_per_shot': observed//nwords})
    return {'divisor_degree': degree, 'qubits': QUBITS, 'instructions': len(circuit),
            'CCX': paid, 'CCZ': 0, 'HMR': 0,
            'sha256': hashlib.sha256(original).hexdigest(),
            'compressed_sha256': hashlib.sha256(compressed.read_bytes()).hexdigest(),
            'native': outcome}


def encode(q, dest, words):
    q[dest] = ((np.array(words, dtype=np.uint16)[:, None] >> np.arange(12)) & 1).ravel()


def balanced_subset(cases):
    sources = defaultdict(list)
    for row in cases:
        sources[row[0]].append(row)
    limit = 256//len(sources)
    return [row for group in sources.values() for row in group[:limit]]


def run_paired_cuts(emitter, folder, degree, pairs):
    selected = balanced_subset(pairs)
    shots = len(selected)
    n = 1 << (shots-1).bit_length()
    initial = np.zeros((n, QUBITS), dtype=bool)
    want = initial.copy()
    for i, (_, _, lo, hi) in enumerate(selected):
        b, e, u = (lo[j:j+N] for j in (0, N, 2*N))
        gg, comp, v = (hi[j:j+N] for j in (0, N, 2*N))
        if b[degree] != 1 or gg[N-degree] != 1 or (e[0]^comp[0]) != 1 or e[1:] != comp[1:]:
            raise ValueError('incompatible CRT pair')
        encode(initial[i], slice(0, 420), e)
        encode(initial[i], slice(420, 840), b[:degree]+gg[:N-degree])
        encode(want[i], slice(0, 420), v[:degree]+u[:N-degree])
        want[i, 420:840] = initial[i, 420:840]
    results = {}
    for label, blocked, undo in (('pair-schoolbook', False, False), ('pair-blocked', True, False),
                                 ('pair-blocked-roundtrip', True, True)):
        result = run_variant(emitter, folder, degree, label, initial, initial if undo else want,
                             shots, blocked, undo, pair=True)
        result['source_shots'] = [(name, shot) for name, shot, _, _ in selected]
        results[f'{label}-{degree}'] = result
        print(label, degree, result['CCX'], 'paid', shots, 'source shots', flush=True)
    return results


def test_cuts(emitter, folder, cut_paths):
    folder.mkdir(parents=True, exist_ok=True)
    captures = defaultdict(list)
    pairs = defaultdict(list)
    for path in cut_paths:
        rows = list(CUT.iter_unpack(path.read_bytes()))
        if len(rows) % 2:
            raise ValueError('captured norm split has an unmatched branch')
        for (shot, level, b, *lo), (other_shot, other_level, g, *hi) in zip(rows[::2], rows[1::2], strict=True):
            if (shot, level) != (other_shot, other_level) or level != 0 or b+g != N or min(b, g) < 1:
                raise ValueError('invalid captured norm boundary')
            pairs[b].append((path.name, shot, lo, hi))
            captures[b].append((path.name, shot, lo))
            captures[g].append((path.name, shot, hi))
    # The two modal divisors come only from the unmodified official-input panel.
    # Quotient degrees are compile-time parameters of this physical kernel.
    degrees = sorted(captures, key=lambda d: (-len(captures[d]), d))[:2]
    results = {'scope': 'monic division boundary, inputs derived by CPU from official syndromes',
               'cut_files': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in cut_paths},
               'cases_by_degree': {d: len(v) for d, v in sorted(captures.items())}, 'variants': {}}
    for degree in degrees:
        chosen = balanced_subset(captures[degree])
        shots = len(chosen)
        n = 1 << (shots-1).bit_length()
        q = np.zeros((n, QUBITS), dtype=bool)
        rng = np.random.default_rng(2026121201+degree)
        q[:, 864:888] = rng.integers(0, 2, size=(n, 24), dtype=np.uint8).astype(bool)
        want = q.copy()
        for i, (_, _, words) in enumerate(chosen):
            b, e, g = (np.array(words[j:j+N], dtype=np.uint16) for j in (0, N, 2*N))
            if b[degree] != 1 or np.any(b[degree+1:]) or np.any(g[N-degree:]):
                raise ValueError('nonmonic divisor or overlong quotient')
            q[i, :420] = ((e[:, None] >> np.arange(12)) & 1).ravel()
            q[i, 420:840] = ((b[:, None] >> np.arange(12)) & 1).ravel()
            y = np.zeros(N, dtype=np.uint16)
            y[degree:] = g[:N-degree]
            want[i, :420] = ((y[:, None] >> np.arange(12)) & 1).ravel()
            want[i, 420:840] = q[i, 420:840]
        for label, blocked, undo in (('schoolbook', False, False), ('blocked', True, False),
                                     ('blocked-roundtrip', True, True)):
            result = run_variant(emitter, folder, degree, label, q, q if undo else want, shots, blocked, undo)
            result['source_shots'] = [(name, shot) for name, shot, _ in chosen]
            results['variants'][f'{label}-{degree}'] = result
            print(label, degree, result['CCX'], 'paid', shots, 'source shots', flush=True)
    pair_degrees = sorted(pairs, key=lambda d: (-len(pairs[d]), d))[:2]
    for degree in pair_degrees:
        results['variants'].update(run_paired_cuts(emitter, folder, degree, pairs[degree]))
    (folder/'native-division.json').write_text(json.dumps(results, indent=2)+'\n', encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('emitter', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('cuts', type=Path, nargs='+')
    args = parser.parse_args()
    test_cuts(load_emitter(args.emitter), args.output, args.cuts)
