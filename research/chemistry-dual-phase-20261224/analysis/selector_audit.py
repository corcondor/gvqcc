"""Exceptional-column audit of PR #702 (depends on inner.py and rebuild.py).

Reduce three selectors to two, allowing arbitrary nonlinear recoding of
the observed classes and independently changing both tail controls and
linear output on each new class. Reject merges by a binary rank test.
A second test allows arbitrary splitting of the remaining 24 rows when
two large classes are held together. It still enforces the four-corner XOR
identity on each tail operand. Neither test bounds arbitrary circuits.
"""
from collections import defaultdict
from functools import lru_cache
import json
from inner import M, addresses, apply, bs, ids, null, red, root, word
from rebuild import NativeKMB, check

BANKS = (2, 3, 4, 6, 8, 9, 10, 12, 13, 14)
LOWMASK = [((1 << (16 * 77)) - 1) // 65535 << x & M for x in range(16)]


def trace(k):
    c = NativeKMB.read(root / f'angle_k_{k}.kmb')
    check(k, c)
    a, b = word(k - 1), word(k)
    wires = addresses + a + [0] * 82
    A = [M] + addresses + [a[i+5] ^ a[i+6] for i in range(0, 35, 7)]
    tail = []
    for op in c.ops:
        if op.raw == 17:
            wires[op.wires[0]] ^= M
        if op.raw == 33:
            i, j = op.wires
            wires[j] ^= wires[i]
        if op.raw == 49:
            i, j, t = op.wires
            f, g = wires[i], wires[j]
            wires[t] ^= f & g
            if t >= 46:
                A.append(f & g)
            else:
                tail.append((f, g))
    B = bs(A)
    assert all(red(B, f)[0] == 0 for pair in tail for f in pair)
    D = [u ^ v for i, (u, v) in enumerate(zip(a, b)) if i % 7 < 6]
    P = bs(A + [f & g for f, g in tail])
    assert len(P) == len(A) + len(tail)
    rows = [red(P, v) for v in D]
    assert all(r == 0 for r, _ in rows)
    out = [sum(((z >> i) & 1) << j for j, (_, z) in enumerate(rows))
           for i in range(len(P))]
    # The three selector gates are precisely the last three pivots
    # of the kernel of restriction outside the exceptional column.
    hits = []
    for x, m in enumerate(LOWMASK):
        K = null([v & (M ^ m) for v in A])
        if len(K) == 4:
            hits.append((x, m, K))
    (x, m, K), = hits
    assert x >= 3 and apply(A, K[0]) == m
    pivots = [v.bit_length()-1 for v in K[1:]]
    assert all(A[i] & (M ^ m) == 0 for i in pivots)
    keep = sum(1 << i for i in range(len(A)) if i not in pivots)
    def stripped(v):
        return apply(A, red(B, v)[1] & keep)
    T = [(stripped(f), stripped(g), s)
         for (f, g), s in zip(tail, out[len(A):])]
    target = []
    for j, d in enumerate(D):
        d ^= apply(A, keep & rows[j][1])
        for f, g, s in T:
            if s >> j & 1:
                d ^= f & g
        assert d & (M ^ m) == 0
        target.append(d)
    classes = defaultdict(list)
    for y in range(76):
        n = 16 * y + x
        label = sum(((A[i] >> n) & 1) << t for t, i in enumerate(pivots))
        classes[label].append(n)
    return x, classes, T, target


def audit(k):
    x, classes, T, target = trace(k)
    labels = sorted(classes, key=lambda h: -len(classes[h]))
    full = (1 << len(labels))-1
    def equations(ns):
        # Consecutive blocks of 30 bits encode the output words on ns.
        # Multiplication by s replicates s in each occupied block.
        def pack(v):
            return sum(((v >> n) & 1) << (30*j) for j, n in enumerate(ns))
        const = pack(M)
        cols = []
        for f, g, s in T:
            cols.extend((pack(f) * s, pack(g) * s))
        cols += [const << j for j in range(30)]
        gap = sum(pack(d) << j for j, d in enumerate(target))
        return cols, gap

    def solve(ns):
        cols, gap = equations(ns)
        B = bs(cols)
        return len(B), int(red(B, gap)[0] != 0)

    @lru_cache(None)
    def rank_gap(mask):
        ns = [n for i in ids(mask) for n in classes[labels[i]]]
        return solve(ns)
    @lru_cache(None)
    def dp(m):
        if not m:
            return (1,)
        counts = [0] * (m.bit_count()+1)
        b = m & -m
        u = m
        while u:
            if u & b and not rank_gap(u)[1]:
                for j, n in enumerate(dp(m ^ u)):
                    counts[j+1] += n
            u = (u-1) & m
        return tuple(counts)
    for i in range(len(labels)):
        assert not rank_gap(1 << i)[1]
    counts = dp(full)
    # Seven nonzero possible kernels on the old three-bit label.
    collisions = []
    for delta in range(1, 8):
        bad = []
        for i, u in enumerate(labels):
            if u ^ delta in labels[:i]:
                j = labels.index(u ^ delta)
                r, gap = rank_gap((1 << i) | (1 << j))
                if gap:
                    bad.append((i, j, r))
        collisions.append(bad)
    def anchor(i):
        # Recover common shifts on the two fibers.
        def solution_space(ns):
            cols, gap = equations(ns)
            r, v = red(bs(cols), gap)
            assert not r
            return v, null(cols)

        saved = [classes[labels[o]] for o in [0, i]]
        others = sum((classes[u] for j, u in enumerate(labels) if j not in [0, i]), [])
        assert solve(saved[0] + saved[1])[1] == 1
        outsiders = [p for p in others if any(not solve(c+[p])[1] for c in saved)]
        assert not outsiders
        # A and B consume distinct symbols, and no other row can use them.
        # Thus two symbols C, D remain. The shifts on operands are affine
        # in the two bits. Their C-D difference is the A-B difference.
        # The last 30 coordinates are unrestricted output constants.
        assert len(others) == 24
        basis = [solution_space(c) for c in saved]
        modes = [basis[0][0] ^ basis[1][0]] + [a for _, L in basis for a in L] + [1 << (2*len(T)+j) for j in range(30)]
        # On any subset, the two unknown labels can be swapped, so fix row zero.
        point_count = 14
        ns = others[:point_count]
        cols, gap = equations(ns)
        B = bs(cols)
        pivots = sorted(B, reverse=True)
        # Use a *linear* quotient map. Early termination at the first
        # nonpivot would give nonlinear representatives under XOR.
        def rem(x):
            for j in pivots:
                if x >> j & 1:
                    x ^= B[j][0]
            return x
        g = rem(gap)
        inc = [[rem(apply(cols, f) & (((1<<30)-1) << (30*j))) for f in modes] for j in range(1, point_count)]
        parts = [0]*len(modes)
        # As we traverse binary-reflected Gray order, only one row of
        # the D cell changes at a time. The switch mask is (r ^ (r>>1))<<1.
        solutions = []
        for r in range(1 << (point_count-1)):
            if r:
                row = inc[(r & -r).bit_length()-1]
                parts = [x^y for x,y in zip(parts, row)]
            if red(bs(parts[1:]), g ^ parts[0])[0] == 0:
                solutions.append(r ^ (r >> 1))
        return dict(anchor=labels[i], remaining=len(others), sample_rows=[n//16 for n in ns],
                    assignments=1 << (point_count-1), surviving=len(solutions))
    anchors = [anchor(i) for i, u in enumerate(labels) if len(classes[u]) == 12]
    assert anchors and not any(a["surviving"] for a in anchors)
    assert not any(counts[:5]) and counts[5] and all(collisions)
    return dict(bank=k, x3=x, labels=labels, sizes=[len(classes[h]) for h in labels],
                min_classes=next(i for i, n in enumerate(counts) if n),
                partitions_by_classes=counts, surviving_linear=sum(not b for b in collisions),
                witnesses=collisions, split_test=anchors)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print(json.dumps([audit(k) for k in BANKS], indent=2))
