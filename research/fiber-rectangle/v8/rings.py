"""Wang parity blocks and two-port necklaces. Spins and vertices are numbered from 0."""
from itertools import combinations, permutations, product
from math import prod
from functools import lru_cache


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def signbit(p):
    return sum(x > y for x, y in combinations(p, 2)) % 2


def block(r, letter):
    """Return n,edges with ports 0,1. X is ++, T is --, Y is +- ."""
    edges = []
    n = r
    for parity in {'X': (0, 0), 'T': (1, 1), 'Y': (0, 1)}[letter]:
        for p in permutations(range(r)):
            if signbit(p) == parity:
                center = n
                n += 1
                for i, v in enumerate(p, 1):
                    for _ in range(i):
                        edges.extend([(v, n), (center, n)])
                        n += 1
    return n, edges


def necklace(r, word):
    if r < 2 or len(word) < 2:
        raise ValueError('r and the number of blocks must be at least two')
    n = len(word)
    edges = []
    for i, letter in enumerate(word):
        size, piece = block(r, letter)
        idx = [i, (i+1) % len(word)] + list(range(n, n+size-2))
        edges.extend(tuple(sorted((idx[u], idx[v]))) for u, v in piece)
        n += size-2
    assert len(set(edges)) == len(edges) and all(0 <= u < v < n for u, v in edges)
    return {'r': r, 'word': word, 'n': n, 'edges': sorted(edges)}


def factors(r, h, A):
    """Return U and V as a cached callable. Internal paths have two edges."""
    s = len(A)
    M = mul([[x*h[i] for i, x in enumerate(row)] for row in A], A)
    perms = [[], []]
    for p in permutations(range(r)):
        perms[signbit(p)].append(p)

    @lru_cache(None)
    def center(z):
        return sum(h[i]*prod(row[v]**k for k, v in enumerate(z, 1)) for i, row in enumerate(M))

    def uv(z):
        assert len(z) == r and all(0 <= i < s for i in z)
        return tuple(prod(center(tuple(z[i] for i in p)) for p in ps) for ps in perms)
    return uv


def gap(A):
    r = len(A)
    u, v = factors(r, [1]*r, A)(tuple(range(r)))
    return u-v


def kernels(r, h, A):
    s = len(A)
    uv = factors(r, h, A)
    mats = {l: [[0]*s for _ in range(s)] for l in 'XTY'}
    for z in product(range(s), repeat=r):
        u, v = uv(z)
        for letter, value in [('X', u*u), ('T', v*v), ('Y', u*v)]:
            mats[letter][z[0]][z[1]] += value*prod(h[i] for i in z[2:])
    assert transpose(mats['X']) == mats['T'] and transpose(mats['Y']) == mats['Y']
    return mats


if __name__ == '__main__':
    import argparse
    import json
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('r', type=int)
    ap.add_argument('word', help='word on X, T and Y, e.g. XXTY')
    args = ap.parse_args()
    print(json.dumps(necklace(args.r, args.word), separators=(',', ':')))
