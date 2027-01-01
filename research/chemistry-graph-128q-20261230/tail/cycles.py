"""Exact cycle-matrix certificates for the supplied A9R2 angle banks."""
import hashlib
import json
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
from cycle_data import N, basis, bits, parse, put, rows, split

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


def low_rank(T, height):
    # All 155 planes in F_2^5. Store masks in terminal-index order.
    short = [span(t[:5]) for t in T]
    histogram = Counter()
    candidates = set()
    for a, b in combinations(range(1, 32), 2):
        if b >= (a ^ b):
            continue
        K = basis(i for i in range(1, 32)
                  if (i & a).bit_count() % 2 == (i & b).bit_count() % 2 == 0)
        assert len(K) == 3
        piv, kernel = {}, []
        for i, col in enumerate(short):
            image = sum(col[h] << (j * height) for j, h in enumerate(K))
            added, v = put(piv, image, 1 << i)
            if not added:
                kernel.append(v)
        histogram[len(kernel)] += 1
        candidates.update(span(kernel))
    assert sum(histogram.values()) == 155
    assert 0 in candidates and all((1 << i) in candidates for i in range(len(T)))
    assert all(1 <= len(basis(t)) <= 2 for t in T)
    pairs = []
    for v in sorted(candidates):
        if v.bit_count() < 2:
            continue
        cols = (xor(T[i][j] for i in bits(v)) for j in range(len(T[0])))
        piv = {}
        for c in cols:
            put(piv, c)
            if len(piv) > 2:
                break
        if len(piv) <= 2:
            assert len(piv) == 2 and v.bit_count() == 2
            pairs.append(list(bits(v)))
    return dict(planes_by_nullity=dict(sorted(histogram.items())),
                distinct_masks=len(candidates), rank_two_pairs=pairs)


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


def output_bounds(T, S, height):
    # r output matrices, each with d columns of 'height' bits.
    masks = basis(rows(S, 46))
    d, r = len(T[0]), len(masks)
    O = [span([xor(T[i][j] for i in bits(v)) for j in range(d)]) for v in masks]
    assert r == len(basis(S))
    for h in range(1, 1 << d):
        assert len(basis(o[h] for o in O)) == r
    # No rank-one high-mode slice: if its rows are in <h>, it annihilates h^perp.
    for h in range(1, 1 << d):
        p = h & -h
        piv = {}
        for j in range(d):
            e = 1 << j
            if e == p:
                continue
            w = e ^ (p if h & e else 0)
            for o in O:
                put(piv, o[w])
            if len(piv) == height:
                break
        assert len(piv) == height, h
    assert d > 6  # Any combination of two sequential gates has rank at most 6.
    # Fundamental circuits in greedy order, not an enumeration of all circuits.
    piv, circuits = {}, []
    for i, s in enumerate(S):
        added, v = put(piv, s, 1 << i)
        if not added:
            circuits.append(list(bits(v)))
    return dict(output_rank=r, high_rank=height, nonzero_low_vectors=(1 << d) - 1,
                min_cycle_rank=d, min_high_slice_rank_at_least=2,
                parallel_lower_bound=1 + (height + 1) // 2,
                sequential_lower_bound=r + 2,
                fundamental_circuit_sizes=sorted(map(len, circuits)),
                largest_fundamental_circuit=max(circuits, key=len))


def inspect_bank(root, z, k):
    path = root / f"angle_k_{k}.kmb"
    paid, F, G = parse(path, z, k)
    U, _ = split(F)
    P = [x & y for x, y, _ in G]
    S = [s for _, _, s in G]
    assert len(S) == len(set(S)) and all(S)
    assert len(basis(U + [v for x, y, _ in G for v in (x, y)])) == len(U)
    assert len(basis(U + P)) == len(U) + len(P)
    grid = rectangle(U, k)
    T = [cycles(grid, p) for p in P]
    height = len(grid) - 1
    report = low_rank(T, height)
    return dict(bank=k, sha256=sha(path), ccx=paid, terminal_count=len(P),
                dim_U=len(U), grid=[len(grid), len(grid[0])],
                grid_sha256=hashlib.sha256(json.dumps(grid).encode()).hexdigest(),
                **report, **check_extensions(grid, U, P, report["rank_two_pairs"]),
                **output_bounds(T, S, height))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    path = root / "submission.npz"
    z = np.load(path, allow_pickle=False)["angle_words"]
    banks = [inspect_bank(root, z, k) for k in range(15)]
    totals = {key: sum(b[key] for b in banks)
              for key in ("ccx", "terminal_count", "tested_lifts", "valid_lifts",
                          "parallel_lower_bound", "sequential_lower_bound")}
    totals["pairs"] = sum(len(b["rank_two_pairs"]) for b in banks)
    print(json.dumps(dict(submission_sha256=sha(path), totals=totals, banks=banks),
                     indent=2))
