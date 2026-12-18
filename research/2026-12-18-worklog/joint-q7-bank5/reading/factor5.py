"""All exact tail factorizations in Bank 5 and a rank test allowing corrections.

Usage: python3 factor5.py bank5_wide.json dfthcsos/submission.npz
Requires NumPy and Python 3.9 or newer without -O.
"""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np


def select(vectors, mask):
    z = 0
    while mask:
        bit = mask & -mask
        z ^= vectors[bit.bit_length() - 1]
        mask ^= bit
    return z


def span(basis):
    result = [0]
    for v in basis:
        result += [r ^ v for r in result]
    return result


def null(vectors):
    """Basis of linear relations, with the latest generator as the pivot."""
    pivots = {}
    result = []
    for j, v in enumerate(vectors):
        relation = 1 << j
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v, relation
                break
            p, r = pivots[i]
            v ^= p
            relation ^= r
        else:
            result.append(relation)
    return result


def exact_pairs(W, a, b):
    """Enumerate all (unordered) pairs of masks giving the prescribed product."""
    f = select(W, a) & select(W, b)
    K = null([h & f for h in W])
    V = [select(W, u) for u in K]
    pairs = set()
    top = 1 << len(K)
    for i, u in enumerate(span(V)):
        x = W[0] ^ u
        # x*(1+v) = f iff x*v = x+f. Solve for v in the span of V.
        R = null([x & z for z in V] + [x ^ f])
        if not R or not (R[-1] & top):
            continue
        for z in span(R[:-1]):
            j = R[-1] ^ top ^ z
            if j >= i:
                p, q = 1 ^ select(K, i), 1 ^ select(K, j)
                assert (select(W, p) & select(W, q)) == f
                pairs.add(tuple(sorted((p, q))))
    return len(K), pairs


def run(certificate, data):
    assert __debug__
    spec = json.loads(Path(certificate).read_text())
    assert hashlib.sha256(Path(data).read_bytes()).hexdigest() == spec['npz_sha256']
    assert len(spec['head']) == 134 and len(spec['tail']) == 94
    with np.load(data) as archive:
        words = archive['angle_words']
    n = words.shape[0]
    assert n == 1219

    def pack(v):
        return int.from_bytes(np.packbits(v.astype(np.uint8), bitorder='little'), 'little')

    def extra(k):
        v = words[:, 5*k:5*k+5]
        return [pack(((x >> 5) ^ (x >> 6)) & 1) for x in v.T]

    assert extra(4) == extra(5)
    W = [(1 << n) - 1] + [pack((np.arange(n) >> j) & 1) for j in range(11)] + extra(4)
    for a, b in spec['head']:
        W.append(select(W, a) & select(W, b))
    assert len(W) == 151 and not null(W)
    dims, counts, ranks = Counter(), Counter(), Counter()
    for a, b, _ in spec['tail']:
        k, pairs = exact_pairs(W, a, b)
        dims[k] += 1
        counts[len(pairs)] += 1
        c = 1 ^ a ^ b
        expected = {tuple(sorted(pair)) for pair in ((a,b), (b,c), (c,a))}
        assert len(expected) == 3 and pairs == expected
        for x in a, b, a ^ b:
            X = select(W, x)
            relations = null(W + [X & h for h in W])
            ranks[2 * len(W) - len(relations)] += 1
            assert len(relations) == 2
    print('rows', n, 'basis', len(W), 'tails', len(spec['tail']))
    print('kernel_dimensions', dict(sorted(dims.items())))
    print('first_controls', sum(v << k for k,v in dims.items()))
    print('exact_pair_counts', dict(counts))
    print('rank_W_plus_XW', dict(ranks))


if __name__ == '__main__':
    run(*sys.argv[1:])
