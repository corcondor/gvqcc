"""Exclude a first independent product using old words on a projected heavy bank."""
import argparse
import hashlib
import itertools
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from endproducts import N, MASK, basis, parse, put, rows, split
from prefix import closure

HERE = Path(__file__).resolve().parent


def combine(values, m):
    z = 0
    while m:
        z ^= values[(m & -m).bit_length() - 1]
        m &= m - 1
    return z


def fibers(U):
    r = rows(U, N)
    freq = Counter(x ^ y for i, x in enumerate(r) for y in r[:i])
    taken, groups = set(), []
    for i, x in enumerate(r):
        if i in taken:
            continue
        g = [j for j, y in enumerate(r) if i == j or freq[x ^ y] > 100]
        taken.update(g)
        if len(g) == 8:
            groups.append(g)
    assert len(groups) == 123 and len(set(sum(groups, []))) == 984
    return groups


def label(groups, V):
    u = rows(V, N)
    first = groups[0]
    pairs = {u[first[i]] ^ u[first[j]]: {i, j} for i, j in itertools.combinations(range(8), 2)}
    assert len(pairs) == 28
    for g in groups:
        edges = [pairs[u[g[0]] ^ u[j]] for j in g[1:]]
        a, = set.intersection(*edges)
        order = [a] + [next(iter(e - {a})) for e in edges]
        g[:] = [g[order.index(j)] for j in range(8)]
    assert all(len(set(u[g[j]] ^ u[g[0]] for g in groups)) == 1 for j in range(8))


def low_test(dg):
    def square(x, y):
        return sum((((x >> i) & 1) * y ^ ((y >> i) & 1) * x ^ ((x & y) & (1 << i))) << (30*i)
                   for i in range(30))
    tests = {(i, j): [square(d[i], d[j]) for d in dg] for i, j in itertools.combinations(range(8), 2)}
    for m in range(1, 128):
        B = {}
        for (i, j), values in tests.items():
            if (m >> i ^ m >> j) & 1:
                for v in values:
                    put(B, v)
            if len(B) == 465:
                break
        assert len(B) == 465


def high_test(groups, V, D, dg, wg):
    full = sum(1 << i for g in groups for i in g)
    table, null, reps = {}, [], []
    for j, v in enumerate(V):
        added, m = put(table, v & full, 1 << j)
        if not added:
            null.append(combine(V, m))
    assert len(null) == 2
    for g in groups:
        t = sum(1 << i for i in g)
        added, m = put(table, t)
        assert not added
        reps.append(combine(V, m))
    short = [i for i in range(N) if not (full >> i & 1)]
    assert len(short) == 235
    raw = np.asarray(dg, '<u4').tobytes() + np.asarray(wg, '<u4').tobytes()
    raw += np.asarray([D[i] for i in short], '<u4').tobytes()
    for v in null + reps:
        raw += sum(((v >> j) & 1) << i for i, j in enumerate(short)).to_bytes(32, 'little')
    result = subprocess.check_output([HERE / 'fibers'], input=raw)
    total, pairs, extra, *hist = map(int, result.split())
    assert total == 1240991 + 4*extra and sum(hist) == pairs
    return dict(support_tests=total, paired_masks=pairs, additional_subsets=extra,
                groups_per_pair={str(i): x for i, x in enumerate(hist, 2) if x})


def check(folder, words, k):
    path = folder / f"angle_k_{k}.kmb"
    count, F, G = parse(path, words, k, check_prefix=True)
    assert count == 209 and len(G) == 93
    U, _ = split(F)
    I, _ = split(F[:47])
    V = basis(I + [z for x, y, s in G for z in (x, y)])
    assert (len(I), len(V), len(U)) == (17, 132, 133)
    dims = closure(I, V)
    assert dims[-1] < 132
    old = [v & MASK for i, v in enumerate(F[12:47]) if i % 7 < 6]
    delta = [(v & MASK) ^ (v >> N) for i, v in enumerate(F[12:47]) if i % 7 < 6]
    assert len(basis(delta)) == 30
    W = rows(old, N)
    D = rows(delta, N)
    groups = fibers(U)
    label(groups, V)
    dg = [[D[i] for i in g] for g in groups]
    wg = [[W[i] for i in g] for g in groups]
    low_test(dg)
    high = high_test(groups, V, D, dg, wg)
    rec = dict(bank=k, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
               closure=dims, low_cases=127, low_rank=465, high=high)
    return rec


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    a = p.parse_args()
    words = np.load(a.folder / "submission.npz", allow_pickle=False)["angle_words"]
    report = []
    for k in (1, 5, 7, 11):
        report.append(check(a.folder, words, k))
        print(k, file=sys.stderr, flush=True)
    print(json.dumps(report, indent=2))
