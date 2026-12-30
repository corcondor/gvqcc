"""Exact cycle-matrix certificates for the supplied A9G2 angle banks."""
import hashlib
import json
import sys
import subprocess
from math import comb
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
from cycle_data import MASK, N, basis, bits, parse, put, rows, split

if not __debug__:
    raise RuntimeError("Run without -O. Assertions are certificate checks.")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def xor(values):
    w = 0
    for v in values:
        w ^= v
    return w


def span(vectors):
    out = [0]
    for v in vectors:
        out += [x ^ v for x in out]
    return out


def rectangle(U, k):
    # Heuristic discovery, followed by checking the entire subgrid.
    labels = rows(U, N)
    freq = Counter(a ^ b for a, b in combinations(labels, 2))
    size, cutoff = (8, 90) if k in (0, 1, 5, 7, 11) else (13, 70)
    groups, taken = [], set()
    for i, a in enumerate(labels):
        if i in taken:
            continue
        row = [j for j, b in enumerate(labels) if i == j or freq[a ^ b] >= cutoff]
        taken.update(row)
        if len(row) == size:
            groups.append(row)
    first = groups[0]
    pairs = {labels[first[a]] ^ labels[first[b]]: {a, b}
             for a, b in combinations(range(size), 2)}
    assert len(pairs) == size * (size - 1) // 2
    for row in groups:
        edges = [pairs[labels[row[0]] ^ labels[j]] for j in row[1:]]
        a, = set.intersection(*edges)
        ordering = [a] + [next(iter(e - {a})) for e in edges]
        row[:] = [row[ordering.index(j)] for j in range(size)]
    assert len(set(i for row in groups for i in row)) == len(groups) * size
    for j in range(size):
        assert len({labels[row[j]] ^ labels[row[0]] for row in groups}) == 1
    return groups


def cycles(grid, p):
    # Fundamental cycles relative to the first row and first column.
    d = len(grid[0]) - 1
    packed = [sum(((p >> e) & 1) << j for j, e in enumerate(r)) for r in grid]
    return rows([(v >> 1) ^ ((v & 1) * ((1 << d) - 1))
                 for v in (y ^ packed[0] for y in packed[1:])], d)





def closure(start, target):
    # Intersect the span of all products with target by eliminating the products first.
    V, dims = start, [len(start)]
    while True:
        B, C, out = {}, {}, []
        for i, a in enumerate(V):
            for b in V[:i+1]:
                put(B, a & b)
        for i, a in enumerate(target):
            add, m = put(B, a, 1 << i)
            if not add:
                x = xor(target[j] for j in bits(m))
                if put(C, x)[0]:
                    out.append(x)
        assert len(basis(out + V)) == len(out)
        if len(V) == len(out):
            return V, dims
        V = out
        dims.append(len(V))


def certificate(U0, X, Y, S):
    # Any linear projection suffices if all projected syndromes are distinct.
    masks = [7323551227072282766, 16761178672061820402, 5445215452823676573,
             17427471138137466380, 18232082482904275265, 14087456188509585724,
             5218386359825447531]

    def project(v):
        return (v & ((1 << 64) - 1)) ^ xor(masks[i] for i in bits(v >> 64))

    piv, kernel = {}, []
    for i, v in enumerate([*U0, *X, *Y]):
        added, w = put(piv, v, 1 << i)
        if not added:
            kernel.append(w >> len(U0))
    n = len(X)
    H = rows(kernel, 2*n)
    lines = "".join(f"{s} {project(H[i])} {project(H[n+i])}\n"
                    for i, s in enumerate(S))
    run = subprocess.run([Path(__file__).resolve().with_name("distance")],
                         input=lines, text=True, capture_output=True, check=True)
    count, *dependencies = run.stdout.splitlines()
    assert int(count) == sum(comb(n, i) * 3**i for i in range(4))
    deps = [list(map(int, line.split())) for line in dependencies]
    for I in deps:
        assert xor(S[i] for i in I) == 0 and 6 <= len(I) <= 8
        assert len(basis(S[i] for i in I)) == len(I)-1
    return int(count), deps


def check_extensions(grid, U, P, pairs):
    mask = sum(1 << e for row in grid for e in row)
    piv, kernel, full = {}, [], {}
    for q in U:
        put(full, q)
        added, v = put(piv, q & mask, q)
        if not added:
            kernel.append(v)

    def lifts(high, low):
        g = sum(((((high << 1) >> i) & 1) ^ low[j]) << e
                for i, row in enumerate(grid) for j, e in enumerate(row))
        added, y = put(piv.copy(), g)
        assert not added and (y & mask) == g
        return [y ^ z for z in span(kernel)]

    trials = 0
    for i, j in pairs:
        p = P[i] ^ P[j]
        M = cycles(grid, p)
        u, v = basis(M)
        xs = lifts(u, [0] + [int(t in (v, u ^ v)) for t in M])
        ys = lifts(v, [0] + [int(t in (u, u ^ v)) for t in M])
        for x in xs:
            for y in ys:
                trials += 1
                assert put(full.copy(), p ^ (x & y))[0], (i, j)
    return dict(restriction_nullity=len(kernel), tested_lifts=trials, valid_lifts=0)


def image(x, indices):
    return sum(((x >> i) & 1) << j for j, i in enumerate(indices))


def slice_test(patterns, low, high):
    # Patterns include row zero. Test all splits of the eight columns.
    unique = set(patterns)
    for b in range(0, 256, 2):
        def project(c):
            return c & (255 ^ b), (c & b) ^ (b if c & (b & -b) else 0)

        proj = {p: project(p) for p in unique}
        ps = set(proj.values())
        vx, vy = [set(z) for z in zip(*(project(w) for w in low))]
        for x0 in {a for a, _ in ps}:
            ys = {y for a, y in ps if a != x0}
            if len(ys) > 1:
                continue
            for y0 in ys or {y for _, y in ps}:
                active_x = {a for a, _ in ps if a != x0}
                active_y = {y for _, y in ps if y != y0}
                if (any((a ^ c) not in vx for a, c in combinations(active_x, 2)) or
                        any((a ^ c) not in vy for a, c in combinations(active_y, 2))):
                    continue
                z = [proj[e] for e in patterns]
                for axis, zero in ((0, x0), (1, y0)):
                    nz = sum((v[axis] != zero) << i for i, v in enumerate(z))
                    B = basis(v & nz for v in high)
                    if len(basis(B + [v & nz for v in rows([v[axis] for v in z], 8)])) > len(B):
                        break
                else:
                    return True
    return False


def inspect(root, words, k):
    path = root / f"angle_k_{k}.kmb"
    total, F, G = parse(path, words, k)
    U0, _ = split(F[:47])
    U, _ = split(F)
    X, Y, S = zip(*G)
    n = len(X)
    P = [x & y for x, y in zip(X, Y)]
    T = basis([*U0, *X, *Y])
    assert len(basis(T+P)) == len(T)+n
    assert total == len(T) + n - len(U0) + int(k != 0)
    target = [0]*11 + [(v & MASK) ^ (v >> N) for v in F[12:47]]
    residual = [y ^ xor(P[i] for i in bits(v)) for y, v in zip(target, rows(S, 46))]
    assert len(basis(T + residual)) == len(T)
    checks, deps = certificate(U0, X, Y, S)
    grid = rectangle(U, k)
    assert all(not any(cycles(grid, q)) for q in T)
    mats = [cycles(grid, q) for q in P]
    packed = [sum(w << (127*j) for j, w in enumerate(m)) for m in mats]
    assert len(basis(packed)) == n
    if k:
        K, dims = closure(U0, T + P)
        assert len(K) < len(T) and len(basis(T + K)) == len(T)
        low = span(basis(image(a, grid[0]) for a in K))
        high = basis(image(a, [r[0] for r in grid]) for a in K)
    else:
        dims = []
    # Rank tests are necessary, so survivors are unresolved, not solutions.
    memo, reasons = {}, Counter()
    extra_lifts = []

    def survives(mask):
        if mask not in memo:
            M = [xor(mats[i][j] for i in bits(mask)) for j in range(7)]
            reason = "rank"
            if k:
                patterns = [0] + rows([0] + M, len(grid)-1)
                if len(basis(high + [v << 1 for v in M])) <= len(high)+2:
                    reason = "unresolved"
                elif len(set(patterns)) <= 16 and not (len(basis(M)) == 4 and len(set(patterns)) > 12):
                    reason = "unresolved" if slice_test(patterns, low, high) else "slices"
            elif len(basis(M)) <= 2:
                assert len(basis(M)) == 2 and mask.bit_count() == 2
                lift = check_extensions(grid, T, P, [list(bits(mask))])
                extra_lifts.append(dict(pair=list(bits(mask)), **lift))
                reason = "lift"
            reasons[reason] += 1
            memo[mask] = reason == "unresolved"
        return memo[mask]

    unresolved, excluded = [], []
    for I in deps:
        keep = set(range(n)) - set(I)
        assert len(basis(U0 + [v for i in keep for v in (X[i],Y[i])])) == len(T)
        masks = [sum(1 << i for i in J) for r in range(2, len(I)+1, 2)
                 for J in combinations(I, r)]
        hits = [list(bits(v)) for v in masks if survives(v)]
        if hits:
            unresolved.append(dict(indices=I, first_candidates=hits))
        else:
            excluded.append(I)
    assert all(len(c["indices"]) > 6 for c in unresolved)
    return dict(bank=k, sha256=sha(path), ccx=total, terminal=n, initial=len(U0),
                required_controls=len(T), grid=[len(grid),len(grid[0])],
                closure=dims, distinct_syndromes=checks,
                selections_upto_6=sum(comb(n,r) for r in range(1,7)),
                dependency_sizes=sorted(map(len,deps)), mask_counts=dict(reasons),
                excluded=excluded, unresolved=unresolved, extra_lifts=extra_lifts)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    npz = root / "submission.npz"
    words = np.load(npz, allow_pickle=False)["angle_words"]
    banks = []
    for k in (11, 0, 1, 5, 7):
        b = inspect(root, words, k)
        banks.append(b)
        print(k, b["closure"], len(b["excluded"]), len(b["unresolved"]), file=sys.stderr)
    banks.sort(key=lambda b: b["bank"])
    totals = dict(selections_upto_6=sum(b["selections_upto_6"] for b in banks),
                  excluded=sum(len(b["excluded"]) for b in banks),
                  unresolved=sum(len(b["unresolved"]) for b in banks))
    print(json.dumps(dict(submission_sha256=sha(npz), totals=totals, banks=banks), indent=2))
