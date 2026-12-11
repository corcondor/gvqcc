"""Verify exact arithmetic obstructions to direct selectors on the frozen masks."""
import gzip
from itertools import combinations, product
import json
import sys
from hashlib import sha256
from math import isqrt
from fractions import Fraction
from pathlib import Path

U = 1 << 64
P = U // 8


def replay(parent, samples, digest):
    """Bit-sliced Boolean replay on the all-zero HMR branch, one bit per sample."""
    import kickmix as km

    assert sha256(parent.read_bytes()).hexdigest() == digest
    c = km.Circuit.from_file(str(parent))
    assert c.num_qubits == 36
    tape = str(c).splitlines()
    assert tape[:22] == [f'APPEND_TO_REGISTER q{j} r0' for j in range(22)]
    assert tape[22] == 'REGISTER r0 "x"'
    full = (1 << len(samples)) - 1
    q = [sum(((x >> j) & 1) << i for i, x in enumerate(samples))
         for j in range(22)] + [0] * 14
    expected = q.copy()
    stack, bset, controls, events = [True], set(), [], []
    for line, row in enumerate(tape[23:], 24):
        if line == 11529:
            snapshot = {x: sum(((mask >> i) & 1) << k for k, mask in enumerate(q))
                        for i, x in enumerate(samples)}
        op, *args = row.split()
        enabled = stack[-1] and ('if' not in args or args[-1] in bset)
        if op == 'PUSH_CONDITION':
            stack.append(enabled)
            continue
        if op == 'POP_CONDITION':
            stack.pop()
            continue
        if not enabled:
            continue
        if op == 'BIT_INVERT':
            bset.symmetric_difference_update([args[0]])
            continue
        wires = [int(arg[1:]) for arg in args if arg.startswith('q')]
        if op == 'Z_POW':
            if (4 * Fraction(args[1])).denominator != 1:
                controls.append(q[wires[0]])
                events.append(line)
        elif op == 'X':
            q[wires[0]] ^= full
        elif op in ('CX', 'CCX'):
            mask = full
            for source in wires[:-1]:
                mask &= q[source]
            q[wires[-1]] ^= mask
        elif op in ('SWAP', 'CSWAP'):
            a, b = wires[-2:]
            flag = full if op == 'SWAP' else q[wires[0]]
            change = (q[a] ^ q[b]) & flag
            q[a] ^= change
            q[b] ^= change
        elif op == 'HMR':
            q[wires[0]] = 0
            bset.discard(args[1])
        elif op not in ('NEG', 'Z', 'CZ', 'CCZ'):
            raise ValueError(row)
    assert stack == [True] and q == expected
    assert len(controls) == 33 and events[16] == 10984
    return {x: sum(((mask >> i) & 1) << k for k, mask in enumerate(controls))
            for i, x in enumerate(samples)}, snapshot


def verify(doc, parent):
    states = {int(x): value for x, value in doc['states'].items()}
    samples = sorted(states)
    if parent is not None:
        bits, wires = replay(parent, samples, doc['parent_sha256'])
        assert all(states[x] == [bits[x], wires[x]] for x in samples)
    tags, state, y, tol = {}, {}, {}, {}
    for x, (t, h) in states.items():
        assert 1 <= x <= 3133452 and 0 <= t < (1 << 33) and 0 <= h < (1 << 36)
        assert (t >> 27 & 1) == (h >> 31 & 1)
        tags[x], state[x] = t, h
        root = isqrt((1 << 130) // x)
        y[x] = (root + 1) // 2
        tol[x] = root >> 25

    def bound(row, drop):
        assert len(dict(row)) == len(row)
        assert all(type(w) is int and w for x, w in row)
        assert sum(w for x, w in row) == 0
        for j in set(range(33)) - drop:
            assert sum(w for x, w in row if tags[x] >> j & 1) == 0
        radius = sum(abs(w) * tol[x] for x, w in row)
        norm = sum(abs(w) for x, w in row)
        t = sum(w * y[x] for x, w in row)
        dist = min(t % P, (-t) % P)
        return Fraction(2 * (radius - dist) + norm, 2 * norm * U)

    def cell(x, i, j):
        h = state[x]
        return (h >> 31 & 1) + 2 * (h >> i & 1) + 4 * (h >> j & 1)

    free = set()
    others = [i for i in range(36) if i not in (25, 31)]
    maxima = []
    for (i, j), row in doc['free_cell']:
        free.add((i, j))
        u = bound(row, {16, 27})
        assert u < 0
        maxima.append(u)
        sums = [0] * 8
        for x, w in row:
            sums[cell(x, i, j)] += w
        assert not any(sums)
    assert free == set(combinations(others, 2))
    proofs = doc['boolean']['proofs']
    for row in proofs:
        u = bound(row, {16, 27})
        assert u < 0
        maxima.append(u)
    checked = set()
    for i, mask, k in doc['boolean']['matches']:
        row = proofs[k]
        assert sum(w for x, w in row if mask >> cell(x, 25, i) & 1) == 0
        checked.add((i, mask))
    # Constant term annihilated, so complementary truth tables follow.
    assert checked == set(product(others, range(128)))
    occupied = set()
    pack = []
    for row in doc['packs']:
        assert not (occupied & set(dict(row)))
        occupied.update(dict(row))
        pack.append(bound(row, {16}))
    thresholds = ['0', '1.023e-12', '3e-12', '3.1877e-12']
    return dict(
        parent_sha256=doc['parent_sha256'], replayed=parent is not None,
        inputs=len(samples), position=11529, removed=[16, 27],
        free_cell_triples=len(free), q25_triples=len(others),
        triples=len(free)+len(others), truth_tables=(len(free)+len(others))*256,
        lower_bound_on_max_excess_turns=float(-max(maxima)),
        disjoint_witnesses=len(pack), disjoint_inputs=len(occupied),
        disjoint_margin_ceilings_turns=list(map(float, pack)),
        minimum_changed_inputs={m: sum(u < Fraction(m) for u in pack) for m in thresholds},
    )


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    path = Path(__file__).with_name('triples.json.gz')
    doc = json.loads(gzip.decompress(path.read_bytes()))
    parent = Path(sys.argv[1]) if len(sys.argv)>1 else None
    print(json.dumps(verify(doc, parent), indent=2))
