"""34Q weighted binary/ternary schedule using narrow.py arithmetic primitives.
Digits and omission codes run from the least significant to the most significant.
"""

import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

import kickmix as km
from narrow import (
    A,
    Gates,
    constant,
    first_shift,
    load,
    move,
    normalize,
    restore_move,
    square,
    ternary,
)


def binary(g, bundle):
    v, h = move(g, 1)
    for lane in range(4):
        ext = []
        for i in reversed(range(8 + lane, 18, 4)):
            a, b = v[i], v[i + 4] if i + 4 < 18 else 29
            clean = i + 4 >= 18
            if clean:
                g.ccx(24, a, b)
                g.cx(b, a)
            else:
                g.cswap(24, a, b)
            ext.append((24, a, b, clean))
        for q, (w, skip, _) in zip((31, 32, 33), bundle):
            for i in range(lane, 22, 4):
                if i < skip:
                    continue
                d = v[i] if i < 18 else 29
                g.ccx(q, d, 30)
                g.z(30, Fraction(-w, 1 << (49 - i)))
                g.erase(q, d, 30)
        restore_move(g, ext)
    restore_move(g, h)


def encoding(rows, sequence, cuts):
    assert (
        len(sequence) == len(cuts) == 13
        and sequence.count("2") == 6
        and sequence.count("3") == 7
    )
    B = []
    T = []
    w = 1
    for base, c in zip(map(int, sequence), cuts):
        values = tuple((r[1] // w) % base for r in rows)
        (B if base == 2 else T).append((w, int(c, 16), values))
        w *= base
    assert all(0 <= r[1] < w for r in rows)
    assert all(
        sum(v[i] * pw for pw, _, v in B + T) == row[1] for i, row in enumerate(rows)
    )
    return B, T


def transition(g, old, new, parked=False):
    addr = A + ((22,) if len(new) == 256 else ())
    if len(new) == 2 * len(old):
        old = old * 2
    width = 3 if any((x | y) & 1 for x, y in zip(old, new)) else 2
    load(
        g,
        addr,
        list(range(34 - width, 34)),
        [(p ^ q) >> (3 - width) for p, q in zip(old, new)],
        parked,
    )


def route(B, T, old, last, opt):
    # Binary planes can be batched arbitrarily, independently of significance.
    def bundle(indices):
        return tuple(
            sum(((B[k][2][j]) << i) for i, k in enumerate(indices)) for j in range(128)
        )

    trits = [tuple(2 * x for x in v) for _, _, v in T]

    @lru_cache(None)
    def edge(a, b, parked=False):
        g = Gates()
        transition(g, a, b, parked)
        paid = sum(s.startswith(("CCX ", "CSWAP ")) for s in g.rows)
        return paid * 100000 + len(g.rows)

    order = list(range(6))
    path = tuple(range(7))
    if opt:

        def binary_score(s):
            a, b = bundle(s[:3]), bundle(s[3:])
            return edge(old, a) + edge(a, b) + edge(b, trits[0])

        # Every partition into consecutive-wire groups of three. The optimizer
        # does not claim to enumerate 6! wire permutations.
        order = min(
            [
                list(c) + sorted(set(range(6)) - set(c))
                for c in combinations(range(6), 3)
            ],
            key=binary_score,
        )
        lastbin = bundle(order[3:])

        def path_score(seq):
            first = edge(lastbin, trits[seq[0]])
            body = sum(
                edge(trits[min(i, j)], trits[max(i, j)], True)
                for i, j in zip(seq, seq[1:])
            )
            return first + body + edge(trits[seq[-1]], last)

        path = min(permutations(range(7)), key=path_score)
    return order, path, bundle, trits


def build(sequence, cuts, table, dest, opt=True):
    rows = json.loads(Path(table).read_text())
    B, T = encoding(rows, sequence, cuts)
    g = Gates()
    normalize(g)
    old = (0,) * 128

    def step(new, parked=False):
        nonlocal old
        transition(g, old, new, parked)
        old = new

    for z in range(0, 30, 3):
        step(tuple((r[0] >> z) & 7 for r in rows))
        constant(g, [31, 32, 33], [30 - z - i for i in range(3)])
    q2 = [
        tuple(2 * ((r[i] >> z) & 3) for i in (2, 3) for r in rows)
        for z in range(0, 10, 2)
    ]
    order, path, bundle, trits = route(B, T, old, q2[0], opt)
    for j in (0, 3):
        sub = order[j : j + 3]
        step(bundle(sub))
        binary(g, [B[k] for k in sub])
    h = []
    for j, k in enumerate(path):
        w, skip, _ = T[k]
        step(trits[k], j > 0)
        if j == 0:
            first_shift(g, h, False)
        ternary(g, Fraction(w, 64), skip)
    first_shift(g, h, True)
    for i, new in enumerate(q2):
        step(new)
        square(g, [32, 33], [10 - 2 * i, 9 - 2 * i], 40, 40)
    step((0,) * 256)
    normalize(g, True)
    c = km.Circuit("\n".join(g.rows) + "\n")
    c.to_file(str(dest), format="kmb")
    hist = Counter(s.split()[0] for s in g.rows)
    info = dict(
        sequence=sequence,
        skip_hex=cuts,
        binary_weights=[B[k][0] for k in order],
        trit_weights=[T[k][0] for k in path],
        optimized=opt,
        qubits=c.num_qubits,
        ops=len(c),
        paid=hist["CCX"] + hist["CSWAP"],
        histogram=hist,
        sha256=hashlib.sha256(Path(dest).read_bytes()).hexdigest(),
    )
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    build(*sys.argv[1:5], opt="--simple" not in sys.argv)
