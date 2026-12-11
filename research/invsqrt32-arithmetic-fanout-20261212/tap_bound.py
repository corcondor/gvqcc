"""Enumerate two live coordinates modulo the four preserved input wires.
Instance extracted from the 60073 derivative. All inputs, zero HMR branch.
Original circuit builder Syed Asad Ali. See NOTICE.
"""

import hashlib
import json
import sys
from pathlib import Path

import kickmix
import numpy as np
from trajectory import parse, replay


def span(basis):
    v = [0]
    for z in basis:
        v.extend([u ^ z for u in v])
    return v


def lines(v):
    return {x: i for i, x in enumerate(span(v))}


def check(path):
    sha = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    assert sha == "8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407"
    src = str(kickmix.Circuit.from_file(path)).splitlines()
    i = src.index("HMR q19 b1718") + 3
    assert src[i : i + 2] == ["CX q26 q34", "CCX q20 q34 q19"]
    snap = []

    def hook(j, q, mask):
        if j == i - 23:
            snap.extend(q)

    rots, sg, bad, _, unpack = replay(
        parse(path)[2][: 11396 - 23], np.arange(1, 3133453, dtype=np.uint32), hook
    )
    assert not snap[19]
    vals = [snap[j] for j in [20, 28, 34, 18, 26]]
    a, b, c, d, e = vals
    G = a & (c ^ e)
    U = G ^ ((a ^ c ^ d) & (b ^ c ^ d)) ^ c
    Q = d ^ U
    J = a & (b ^ c ^ Q)
    V = Q ^ J ^ (b & (a ^ c ^ J))
    n = (1 << 3133452) - 1
    taps = [v for j, t, v in rots if i - 23 <= j <= i - 23 + 92]
    assert taps[:4] == [G ^ c ^ e, n ^ U, n ^ J ^ c ^ e, n ^ V] and not (
        taps[0] & taps[2]
    )
    dom = np.unique(sum(unpack(v) << j for j, v in enumerate(vals))).tolist()
    assert len(dom) == 27
    return dom


def solve(dom):
    const = (1 << len(dom)) - 1
    X = [sum((x >> i & 1) << k for k, x in enumerate(dom)) for i in range(5)]
    a, b, c, d, e = X
    G = a & (c ^ e)
    U = G ^ ((a ^ c ^ d) & (b ^ c ^ d)) ^ c
    Q = d ^ U
    J = a & (b ^ c ^ Q)
    V = Q ^ J ^ (b & (a ^ c ^ J))
    T = G ^ J
    P = [a, b, c, e]
    I = lines(X + [const])
    targets = [U, T, V]
    F = lines(X + [const] + targets)
    assert len(I) == 64 and len(F) == 512

    def products(L):
        vs = span(L)
        return {x & y for i, x in enumerate(vs) for y in vs[:i]}

    first = products(X) - set(I)
    mixed = first & set(F)
    assert len(first) == 465
    assert not mixed
    # With four ANDs, the three desired dimensions + any first product
    # leave no space for products outside the indicated ambient space.
    reps = {min(w ^ i for i in I) for w in first}

    def norm(z):
        return min(z ^ v for v in const_space)

    const_space = span(P + [const])

    def state(x, y):
        return tuple(sorted({0, x, y, x ^ y}))

    counts = [0] * 5
    wins = []
    for w in sorted(reps):
        B = span([d, w] + targets)
        idx = {norm(v): k for k, v in enumerate(B)}
        assert len(idx) == 32

        def options(z):
            vs = span(P + [z])
            return {
                k
                for i, x in enumerate(vs)
                for y in vs[:i]
                if (k := idx.get(norm(x & y))) is not None
            }

        opts = {}
        states = {(state(1, 2), 0)}
        counts[1] += 1
        for depth in range(2, 5):
            adv = set()
            for live, seen in states:
                for keep in live:
                    if keep not in opts:
                        opts[keep] = options(B[keep])
                    for prod in opts[keep]:
                        for before in live:
                            if before and before == keep:
                                continue
                            new = state(keep, before ^ prod)
                            visited = seen | sum(
                                1 << k for k, g in enumerate([4, 8, 16]) if g in new
                            )
                            adv.add((new, visited))
            states = adv
            counts[depth] += len(states)
            if not states:
                break
        if any(s == 7 for _, s in states):
            wins.append((w, sum(s == 7 for _, s in states)))
    assert not wins
    return dict(
        domain=dom,
        first_product_cosets=len(reps),
        first_products_in_target_extension=len(mixed),
        surviving_states_by_depth=counts[1:],
        solutions=wins,
    )


if __name__ == "__main__":
    print(json.dumps(solve(check(sys.argv[1])), indent=2))
