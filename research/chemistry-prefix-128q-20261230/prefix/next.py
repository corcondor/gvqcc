"""Check the second independent XOR in each surviving minimal dependency."""
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from free import (basis, closure, cycles, image, parse, put, rectangle, rows,
                  sha, slice_test, span, split, xor)


def axes(values, b):
    # A union of one horizontal and one vertical line must include the first point.
    x0 = y0 = missing_x = missing_y = None
    for p in values:
        x = p & (255 ^ b)
        y = (p & b) ^ (b if p & (b & -b) else 0)
        if x0 is None:
            x0, y0 = x, y
        if x != x0:
            missing_y = y if missing_y in (None, y) else -1
        if y != y0:
            missing_x = x if missing_x in (None, x) else -1
        if missing_x == missing_y == -1:
            return False
    return True


def high_filter(M, A, hv, height):
    # Can c, cx and cy lie in D while c lies outside hv?
    x, y = basis(t << 1 for t in A)
    D = basis(hv + [t << 1 for t in M])
    piv = {}
    for d in D:
        for j in range(3):
            put(piv, d << (j * height))
    controls = []
    for i in range(height):
        v = 1 << i
        added, c = put(piv, v | ((v & x) << height) | ((v & y) << (2*height)), v)
        if not added:
            controls.append(c)
    return len(basis(hv + controls)) > len(hv)


def parallel(M, A, high, low, hv, L, patterns, p0, groups):
    # Q = (P+f)g + lambda h, or Q=fg + lambda h.
    raw, reduced = [], []
    for v in groups.values():
        t = next(iter(v))
        B = basis(x ^ t for x in v)
        raw.append(len(B))
        reduced.append(len(basis(B + low))-len(low))
    if max(reduced) > 2:
        return False
    if min(reduced) == 2 and max(raw) > 2:
        labels = defaultdict(int)
        for i, label in enumerate(zip(patterns,p0)):
            labels[label] |= 1 << i
        if len(basis(high + list(labels.values()))) == len(high) + len(labels)-1:
            return False
    # Project out the known high directions and the two low directions of P.
    contracted = [xor(t for i,t in enumerate(M) if w >> i & 1) << 1
                  for w in range(1,128) if all((w & l).bit_count()%2 == 0 for l in L)]
    r = len(basis(hv + contracted))-len(hv)
    if r > 2:
        return False
    if r == 2 and min(raw) > 2:
        return high_filter(M, A, hv, len(p0))
    return True


def combined_mask(patterns, p0):
    labels = set(zip(patterns,p0))
    unique = set(patterns)
    for b in range(0,256,2):
        if not axes(unique,b):
            continue
        A = 255 ^ b
        def y(p):
            return (p & b) ^ (b if p & (b & -b) else 0)
        for x0 in {p & A for p in unique}:
            ys = {y(p) for p in unique if p & A != x0}
            if len(ys) > 1:
                continue
            spans = {(p ^ z) & A for p,z in labels if p & A != x0}
            if len(spans) > 4:
                continue
            for y0 in ys or {y(p) for p in unique}:
                if len({y(p ^ z) for p,z in labels if y(p) != y0}) <= 4:
                    return True
    return False


def inspect_extension(I, pair, mats, grid, K):
    x, y = pair
    A = [a ^ b for a,b in zip(mats[x],mats[y])]
    assert len(basis(A)) == 2
    p0 = [0]+rows([0]+A, len(grid)-1)
    high = basis(image(a,[r[0] for r in grid]) for a in K)
    hv = basis(high+[m << 1 for m in A])
    low = basis(image(a,grid[0]) for a in K)
    low2 = span(basis(low+p0))
    L = basis(v >> 1 for v in p0)
    remaining = []
    for r in range(2, len(I)+1, 2):
        for J in combinations(I, r):
            if set(pair) == set(J):
                continue
            M = [xor(mats[i][j] for i in J) for j in range(7)]
            patterns = [0]+rows([0]+M, len(grid)-1)
            groups = defaultdict(set)
            for value, label in zip(patterns,p0):
                groups[label].add(value)
            # An additive h with neither control using h. If neither uses P, its
            # rank modulo high alone is <= 2, also checked explicitly.
            a = len(basis(high+[m<<1 for m in M])) <= len(high)+2
            a |= parallel(M,A,high,low,hv,L,patterns,p0,groups)
            # h and P occur independently in the two controls.
            gg = sorted(groups.items(), key=lambda kv: -len(kv[1]))
            b = max(map(len,groups.values())) <= 16 and any(
                all(axes(v,t ^ label) for label,v in gg) for t in range(0,256,2))
            # Only h or h+P occurs in a control.
            unique = set(patterns)
            c = (len(unique) <= 64 and combined_mask(patterns,p0)
                 and slice_test(patterns,low2,hv))
            if a or b or c:
                remaining.append(dict(mask=J, additive=a, independent=b, combined=c))
    return dict(indices=I, first=pair, checked=(1 << (len(I)-1))-2, remaining=remaining)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    old = json.loads(Path(__file__).with_name("record.json").read_text())
    npz = root / "submission.npz"
    assert sha(npz) == old["submission_sha256"]
    words = np.load(npz, allow_pickle=False)["angle_words"]
    results = []
    for rec in sorted(old["banks"],key=lambda b:(b["bank"] != 5,b["bank"])):
        k = rec["bank"]
        if not rec["unresolved"]:
            continue
        path = root / f"angle_k_{k}.kmb"
        assert rec["sha256"] == sha(path)
        _, F, G = parse(path,words,k)
        U0,_ = split(F[:47])
        U,_ = split(F)
        X,Y,_ = zip(*G)
        P = [a & b for a,b,_ in G]
        grid = rectangle(U,k)
        mats = [cycles(grid,q) for q in P]
        T = basis([*U0,*X,*Y])
        K,_ = closure(U0,T+P)
        for v in sorted(rec["unresolved"],key=lambda v:len(v["indices"])):
            pair, = v["first_candidates"]
            res = inspect_extension(v["indices"],pair,mats,grid,K)
            print(k, pair, len(res["remaining"]), file=sys.stderr)
            results.append(dict(bank=k,**res))
    print(json.dumps(results,indent=2))
