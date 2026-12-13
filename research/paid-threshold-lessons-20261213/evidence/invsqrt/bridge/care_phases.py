"""Find cheap guarded CCZ phases by adding an actually live fourth variable."""

import argparse
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import random

import kickmix
import numpy as np
import sym
from expected import count
from temporal_scan import Gate, Tape


class Basis:
    def __init__(self, columns):
        self.rows = {}
        for k, value in enumerate(columns):
            remainder, witness = self.reduce(value)
            if remainder:
                self.rows[remainder.bit_length()] = remainder, witness ^ (1 << k)

    def reduce(self, value):
        witness = 0
        while value:
            row = self.rows.get(value.bit_length())
            if row is None:
                break
            value ^= row[0]
            witness ^= row[1]
        return value, witness


@lru_cache(maxsize=None)
def fit(care, limit):
    active = [word for word in range(16) if care >> word & 1]
    target = [4 * ((word & 7) == 7) for word in active]
    terms = list(range(1, 16))
    parity = {m: [(word & m).bit_count() & 1 for word in active] for m in terms}
    pack = lambda values: sum((value & 1) << i for i, value in enumerate(values))
    packed = {m: pack(parity[m]) for m in terms}
    wires = [parity[1 << j] for j in range(4)]
    pairs = list(combinations(range(4), 2))
    line = Basis(map(pack, wires))
    square = Basis(pack(x & y for x, y in zip(wires[i], wires[j])) for i, j in pairs)
    for size in range(limit + 1):
        for odd in combinations(terms, size):
            checksum = 0
            for m in odd:
                checksum ^= packed[m]
            if checksum:
                continue
            v = [(want - sum(parity[m][j] for m in odd)) // 2 for j, want in enumerate(target)]
            rem, u = line.reduce(pack(v))
            if rem:
                continue
            rem, q = square.reduce(pack((z - sum(col[j] for i, col in enumerate(wires) if u >> i & 1)) // 2
                                        for j, z in enumerate(v)))
            if rem:
                continue
            return odd, tuple(i for i in range(4) if u >> i & 1), tuple(pair for i, pair in enumerate(pairs) if q >> i & 1)
    return None


def sampled_care(tape, gate, extra):
    en = tape.guard(gate)
    cols = [tape.q[i] for i in (*gate.wires, extra)]
    out = 0
    for word in range(16):
        value = en
        for j, col in enumerate(cols):
            value &= col if word >> j & 1 else ~col
        if value:
            out |= 1 << word
    return out


def exact_care(tape, gate, extra):
    en = tape.guard(gate)
    cols = [tape.q[i] for i in (*gate.wires, extra)]
    out = 0
    for word in range(16):
        value = en
        for j, col in enumerate(cols):
            if not value:
                break
            value = sym.mul(value, col if word >> j & 1 else sym.add(tape.one, col))
        if value:
            out |= 1 << word
    return out


def emit(gate, extra, solution):
    wires = [f'q{k}' for k in (*gate.wires, extra)]
    odd, linear, pairs = solution
    guard = f' if {gate.guard}' if gate.guard else ''
    out = []
    for mask in odd:
        selected = [wires[j] for j in range(4) if mask >> j & 1]
        prep = [f'CX {q} {selected[0]}' for q in selected[1:]]
        out.extend(prep + [f'Z_POW {selected[0]} 0.25{guard}'] + prep[::-1])
    out.extend(f'Z_POW {wires[j]} 0.5{guard}' for j in linear)
    out.extend(f'CZ {wires[i]} {wires[j]}{guard}' for i, j in pairs)
    return out


def check_identity(care, solution):
    odd, linear, pairs = solution
    for word in range(16):
        if care >> word & 1:
            phase = sum((word & m).bit_count() % 2 for m in odd)
            phase += 2 * sum(word >> i & 1 for i in linear)
            phase += 4 * sum((word >> i & 1) and (word >> j & 1) for i, j in pairs)
            assert phase % 8 == 4 * ((word & 7) == 7)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--limit', type=int, default=4)
    args = parser.parse_args()
    raw = str(kickmix.Circuit.from_file(args.source)).splitlines()
    gates = [Gate.read(i, row) for i, row in enumerate(raw[23:])]
    rng = np.random.default_rng(630145)
    xs = np.r_[np.arange(1, 8193), rng.choice(sym.N - 8192, 8192, replace=False) + 8193]
    tape = Tape(len(xs))
    tape.q = [int.from_bytes(np.packbits((xs >> j) & 1, bitorder='little').tobytes(), 'little')
              for j in range(22)] + [0] * 14
    coins_gen = random.Random(607614)
    coins = {gate.pos: coins_gen.getrandbits(len(xs)) for gate in gates if gate.op == 'HMR'}
    shortlist = {}
    cases = 0
    for gate in gates:
        if gate.op == 'CCZ' and tape.guard(gate):
            matches = []
            for extra in set(range(36)).difference(gate.wires):
                cases += 1
                care = sampled_care(tape, gate, extra)
                if care == 0xffff:
                    continue
                solution = fit(care, args.limit)
                if solution is not None:
                    matches.append((len(solution[0]), extra))
            if matches:
                shortlist[gate.pos] = sorted(matches)
        tape.apply(gate, coins, False)
    print('screened', cases, 'gates shortlisted', len(shortlist), flush=True)
    tape = Tape(0)
    coins = {gate.pos: tape.coin(('m', gate.pos)) for gate in gates if gate.op == 'HMR'}
    recipes = {}
    built = raw[:23]
    for gate in gates:
        best = None
        for _, extra in shortlist.get(gate.pos, ()):
            care = exact_care(tape, gate, extra)
            solution = fit(care, args.limit)
            if solution is None:
                continue
            check_identity(care, solution)
            rows = emit(gate, extra, solution)
            key = len(solution[0]), len(rows), extra
            if best is None or key < best[0]:
                best = key, rows, care, solution
            if key[0] == 0 and key[1] <= 1:
                break
        if best is None:
            built.append(raw[23 + gate.pos])
        else:
            (t, _, extra), rows, care, solution = best
            recipes[gate.pos] = dict(old=raw[23 + gate.pos], extra=extra, care=hex(care), T=t, result=rows)
            built.extend(rows)
        tape.apply(gate, coins, False)
    report = dict(parent=count(str(args.source)), sample_count=len(xs), cases=cases, recipes=recipes, candidate=None)
    if recipes:
        circuit = kickmix.Circuit('\n'.join(built) + '\n')
        circuit.to_file(args.output, format='kmb')
        assert str(kickmix.Circuit.from_file(args.output)).splitlines() == built
        report.update(candidate=count(str(args.output)))
    args.output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
