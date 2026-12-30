"""Can three terminal products be replaced by two with new output directions?"""
import hashlib
import json
import sys
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np

from endproducts import N, basis, parse, split


def check(folder, words, k):
    path = folder / f"angle_k_{k}.kmb"
    count, F, G = parse(path, words, k)
    U, _ = split(F)
    masks = [s for x, y, s in G]
    assert len(set(masks)) == len(G) and 0 not in masks
    P = [x & y for x, y, s in G]
    assert len(basis(U + P)) == len(U) + len(G)
    dirs = set(masks)
    dependent = sum(a < b < (a ^ b) and (a ^ b) in dirs for a in dirs for b in dirs)
    rec = dict(bank=k, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
               triples=comb(len(G), 3), rank_two=dependent)
    if dependent:
        keep = (1 << 76) - 1

        def column(u, j):
            return sum(((u >> (16*y + j)) & 1) << y for y in range(76))

        def mixed(u, j):
            return column(u, j) ^ column(u, 0) ^ (((u ^ (u >> j)) & 1) * keep)

        good = [j for j in range(16) if not any(mixed(v, j) for v in U)]
        cols = [[mixed(v, j) for j in good] for v in P]
        low = min(len(basis(x ^ y for x, y in zip(a, b))) for a, b in combinations(cols, 2))
        assert low > 2
        rec.update(regular_columns=good, minimum_pair_rank=low)
    return rec


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    root = Path(sys.argv[1])
    w = np.load(root / "submission.npz", allow_pickle=False)["angle_words"]
    assert w.shape == (N, 75) and w.dtype.kind in "ui" and w.min() >= 0 and w.max() < 128
    records = [check(root, w, k) for k in range(15)]
    print(json.dumps(dict(banks=records, triples=sum(r["triples"] for r in records),
                          rank_two=sum(r["rank_two"] for r in records)), indent=2))
