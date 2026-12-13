"""Regenerate phase observables across obsolete arithmetic updates.

Original InvSqrt circuit by Syed Asad Ali. See inherited NOTICE.
Candidate generation uses sampled packed shots. Acceptance replays every x
and treats all HMR results as independent symbolic coins.
"""
import argparse
import json
import random
from dataclasses import dataclass
from pathlib import Path

import kickmix
import sym
from expected import count


@dataclass
class Gate:
    op: str
    wires: tuple
    guard: str
    other: str
    pos: int

    @classmethod
    def read(cls, pos, line):
        gate, _, guard = line.partition(' if ')
        op, *args = gate.split()
        return cls(op, tuple(int(k[1:]) for k in args if k.startswith('q')), guard, args[-1] if args else '', pos)


class Tape:
    def __init__(self, n):
        if n:
            rng = random.Random(91239)
            xs = list(range(1, n // 2 + 1)) + rng.sample(range(n // 2 + 1, sym.N + 1), n // 2)
            self.one, self.zero = (1 << n) - 1, 0
            self.q = [sum(1 << k for k, x in enumerate(xs) if x >> j & 1) for j in range(22)] + [0] * 14
            self.add, self.mul = int.__xor__, int.__and__
            self.coin = lambda pos: rng.getrandbits(n)
        else:
            self.one, self.zero = sym.ONE, {}
            self.q = sym.State().q
            self.add, self.mul = sym.add, sym.mul
            self.coin = sym.unknown
        self.bits = {}
        self.stack = [self.one]
        self.sign = self.zero
        self.rotations = []

    def fork(self):
        other = object.__new__(Tape)
        other.__dict__ = self.__dict__.copy()
        other.q, other.bits, other.stack = self.q.copy(), self.bits.copy(), self.stack.copy()
        other.sign, other.rotations = self.zero, []
        return other

    def guard(self, gate):
        val = self.stack[-1]
        return self.mul(val, self.bits.get(gate.guard, self.zero)) if gate.guard else val

    def apply(self, gate, coins, audit=True):
        op, w = gate.op, gate.wires
        q, add, mul = self.q, self.add, self.mul
        en = self.guard(gate)
        if op == 'PUSH_CONDITION':
            self.stack.append(en)
        elif op == 'POP_CONDITION':
            self.stack.pop()
        elif op == 'HMR':
            inv = add(self.one, en)
            val = add(mul(en, coins[gate.pos]), mul(inv, self.bits.get(gate.other, self.zero)))
            self.bits[gate.other] = val
            if audit:
                self.sign = add(self.sign, mul(mul(en, val), q[w[0]]))
            q[w[0]] = mul(inv, q[w[0]])
        elif op == 'BIT_INVERT':
            self.bits[gate.other] = add(self.bits.get(gate.other, self.zero), en)
        elif op in ('X', 'CX', 'CCX'):
            for i in w[:-1]:
                en = mul(en, q[i])
            q[w[-1]] = add(q[w[-1]], en)
        elif op in ('SWAP', 'CSWAP'):
            delta = mul(en, add(q[w[-1]], q[w[-2]]))
            if op == 'CSWAP':
                delta = mul(delta, q[w[0]])
            q[w[-2]], q[w[-1]] = add(q[w[-2]], delta), add(q[w[-1]], delta)
        elif audit and op in ('NEG', 'Z', 'CZ', 'CCZ'):
            for i in w:
                en = mul(en, q[i])
            self.sign = add(self.sign, en)
        elif audit and op == 'Z_POW':
            self.rotations.append((gate.pos, mul(en, q[w[0]])))


def basis(q, one):
    yield ('NEG', ()), one
    for i, x in enumerate(q):
        if not x:
            continue
        yield ('Z', (i,)), x
        for j in range(i):
            prod = x & q[j]
            if prod:
                yield ('CZ', (j, i)), prod


def columns(states, local_bits):
    for pos, state in states:
        frames = [(None, state.stack[-1])]
        frames += [(b, state.stack[-1] & state.bits[b]) for b in sorted(local_bits & state.bits.keys())]
        for bit, en in frames:
            if not en:
                continue
            for (op, wires), signal in basis(state.q, state.one):
                value = en & signal
                if value:
                    yield (pos, bit, op, wires), value


def solve(col, wanted):
    if not wanted:
        return []
    pivots = {}
    tags = []
    for tag, val in col:
        combo = 0
        while val:
            k = val.bit_length()
            if k not in pivots:
                idx = len(tags)
                tags.append(tag)
                pivots[k] = val, combo ^ (1 << idx)
                break
            other, origin = pivots[k]
            val ^= other
            combo ^= origin
        while wanted and wanted.bit_length() in pivots:
            other, origin = pivots[wanted.bit_length()]
            wanted ^= other
            if 'labels' not in locals():
                labels = 0
            labels ^= origin
        if not wanted:
            return [tag for i, tag in enumerate(tags) if labels >> i & 1]
    return None


def compare(tape, gates, coins, start, stop, skip, *, trace=False):
    old, new = tape.fork(), tape.fork()
    states = [(start, new.fork())] if trace else []
    new_bits = set()
    for i in range(start, stop):
        g = gates[i]
        old.apply(g, coins)
        if i not in skip:
            new.apply(g, coins)
        if g.op == 'HMR':
            new_bits.add(g.other)
        if trace and i not in skip and g.op in ('HMR', 'CCX', 'CSWAP', 'POP_CONDITION'):
            states.append((i + 1, new.fork()))
    if trace:
        states.append((stop, new.fork()))
    return old, new, states, new_bits


def sample(gates, shots, max_window):
    state = Tape(shots)
    coins = {g.pos: state.coin(g.pos) for g in gates if g.op == 'HMR'}
    witnesses = []
    for start, first in enumerate(gates):
        if first.op != 'CCX' or not state.guard(first):
            state.apply(first, coins, False)
            continue
        old, child = state.fork(), state.fork()
        old.apply(first, coins)
        for stop in range(start + 1, min(start + max_window, len(gates) - 1)):
            g = gates[stop]
            old.apply(g, coins)
            child.apply(g, coins)
            if old.rotations != child.rotations:
                break
            if old.q == child.q:
                witnesses.append((start, stop + 1, (start,)))
                break
        state.apply(first, coins, False)
    return witnesses


def sample_corrections(gates, shots, witnesses):
    state = Tape(shots)
    coins = {g.pos: state.coin(g.pos) for g in gates if g.op == 'HMR'}
    work = {u: (v, skip) for u, v, skip in witnesses}
    results = []
    for pos, g in enumerate(gates):
        if pos in work:
            end, skip = work[pos]
            old, new, states, bits = compare(state, gates, coins, pos, end, skip, trace=True)
            assert old.q == new.q and old.rotations == new.rotations
            debt = old.sign ^ new.sign
            states.sort(key=lambda pair: (pair[0] != end, -pair[0]))
            correction = solve(columns(states, bits), debt)
            print('temporal', pos, end, None if correction is None else len(correction), flush=True)
            if correction is not None:
                results.append((pos, end, skip, correction))
        state.apply(g, coins, False)
    return results


def verify(gates, plans):
    tape = Tape(0)
    coins = {g.pos: tape.coin(('coin', g.pos)) for g in gates if g.op == 'HMR'}
    work = {u: (v, skip, correction) for u, v, skip, correction in plans}
    accepted = []
    previous = -1
    for pos, gate in enumerate(gates):
        if pos in work and pos >= previous:
            end, skip, correction = work[pos]
            old, new, states, _ = compare(tape, gates, coins, pos, end, skip, trace=True)
            states = dict(states)
            debt = sym.add(old.sign, new.sign)
            for i, bit, op, wires in correction:
                w = states[i]
                pseudo = Gate(op, wires, bit or '', '', i)
                prod = w.guard(pseudo)
                for j in wires:
                    prod = sym.mul(prod, w.q[j])
                debt = sym.add(debt, prod)
            if old.q == new.q and old.bits == new.bits and old.rotations == new.rotations and old.stack == new.stack and not debt:
                accepted.append((pos, end, skip, correction))
                previous = end
        tape.apply(gate, coins, False)
    return accepted


def make(parent, output, shots, max_window):
    header = str(kickmix.Circuit.from_file(str(parent))).splitlines()
    rows, header = header[23:], header[:23]
    gates = [Gate.read(i, line) for i, line in enumerate(rows)]
    witnesses = sample(gates, shots, max_window)
    print('state reconvergences', witnesses, flush=True)
    plans = sample_corrections(gates, shots, witnesses)
    exact = verify(gates, plans)
    skips = {i for _, _, ss, _ in exact for i in ss}
    edits = {}
    for _, _, _, correction in exact:
        for i, bit, op, wires in correction:
            line = ' '.join([op] + [f'q{j}' for j in wires])
            if bit:
                line += f' if {bit}'
            edits.setdefault(i, []).append(line)
    child_rows = header[:]
    for i, row in enumerate(rows):
        child_rows.extend(edits.get(i, ()))
        if i not in skips:
            child_rows.append(row)
    child_rows.extend(edits.get(len(rows), ()))
    circuit = kickmix.Circuit('\n'.join(child_rows) + '\n')
    circuit.to_file(str(output), format='kmb')
    assert str(kickmix.Circuit.from_file(str(output))).splitlines() == child_rows
    receipt = dict(parent=count(str(parent)), child=count(str(output)), reconvergences=witnesses, sampled_plans=plans,
                   exact=exact, inputs=sym.N, all_outcomes=True, reaction_depth=circuit.reaction_depth())
    output.with_suffix('.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('exact', exact, 'metrics', receipt['child'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('parent', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--shots', type=int, default=4096)
    parser.add_argument('--window', type=int, default=120)
    a = parser.parse_args()
    make(a.parent, a.output, a.shots, a.window)

