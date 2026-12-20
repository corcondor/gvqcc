"""Exact planar vanishing tests for symmetric cubics / CFI targets, Part XI.

Usage: python3 ten.py --case prism-blind  OR  python3 ten.py input.json
Input contains either {"A": square symmetric interaction, "h": activity list}
or {"d": dimension, "entries": lexicographic symmetric entries, "K": edge pairing}.
Omit h for unit activities and K for identity. Supply integers or rational strings.
No floating point or eigenvalue tests. No claim of classification above effective
dimension three. Output values are normalized Z, not CFI differences.
"""
import argparse
import json
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import prod


CASES = {
    'prism-blind': dict(d=3, entries=[0,1,0,0,0,0,0,0,0,1], K=[[0,0,1],[0,1,0],[1,0,0]]),
    'null': dict(A=[[0,1,1],[1,1,0],[1,0,0]]),
    'indefinite': dict(A=[[0,1,1],[1,1,0],[1,0,0]], h=[3,1,1]),
    'potts3': dict(A=[[2,1,1],[1,2,1],[1,1,2]]),
    'real': dict(d=3, entries=[-1,3,4,3,4,1,3,-4,-4,-2]),
}


def rational(t):
    if type(t) not in (int, str):
        raise ValueError('Use integers or rational strings, not floats')
    return Q(t)


def matrix(x):
    a = [[rational(t) for t in row] for row in x]
    if not a or a != list(map(list, zip(*a))) or any(len(row) != len(a) for row in a):
        raise ValueError('Need a nonempty symmetric square matrix')
    return a


def eye(d):
    return [[int(i == j) for j in range(d)] for i in range(d)]


def mul(x, y):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*y)] for row in x]


def trace(x):
    return sum(row[i] for i,row in enumerate(x))


def basis(a):
    rows = [row[:] for row in a]
    where = []
    for j in range(len(a)):
        i = len(where)
        k = next((k for k in range(i,len(a)) if rows[k][j]), None)
        if k is None:
            continue
        rows[k], rows[i] = rows[i], rows[k]
        rows[i] = [x/rows[i][j] for x in rows[i]]
        for k in range(len(a)):
            if k != i:
                rows[k] = [x-rows[k][j]*y for x,y in zip(rows[k],rows[i])]
        where.append(j)
    # For symmetric a, a = P a[where,where] P^t. P^t is the pivot row basis.
    return where, rows[:len(where)]


def compress(k, entries):
    # Move each of the three rectangular basis factors to the incident tensor.
    where, p = basis(k)
    d = len(where)
    if d > 3:
        raise ValueError('The ten-test theorem only covers effective dimension <=3')
    c = [[k[i][j] for j in where] for i in where]
    t = {x: Q(0) for x in product(range(d),repeat=3)}
    for (i,j,l), val in entries:
        if val:
            for a,b,u in t:
                t[a,b,u] += val*p[a][i]*p[b][j]*p[u][l]
    return c, t


def prepare(spec):
    if 'A' in spec:
        A = matrix(spec['A'])
        n = len(A)
        h = list(map(rational, spec.get('h', [1]*n)))
        if len(h) != n or len(basis(A)[0]) > 3:
            raise ValueError('Need one activity per state and rank(A) <= 3')
        pairs = list(combinations(range(n), 2))
        k = [[A[a][c]*A[b][d]-A[a][d]*A[b][c] for c,d in pairs] for a,b in pairs]
        @lru_cache(None)
        def f(x,y,z):
            return sum(h[i]*row[x]*row[y]*row[z] for i,row in enumerate(A))
        def value(triple):
            P = [pairs[i] for i in triple]
            L = [1,1]
            for b in product((0,1),repeat=3):
                L[sum(b)%2] *= f(*(p[1-t] for p,t in zip(P,b)))
            return (L[0]-L[1])*prod(h[i]*h[j] for i,j in P)
        return compress(k, ((t,value(t)) for t in product(range(len(pairs)),repeat=3)))
    d = spec['d']
    if type(d) is not int or d < 1 or d > 3:
        raise ValueError('d must be 1, 2 or 3')
    k = matrix(spec.get('K', eye(d)))
    slots = list(combinations_with_replacement(range(d), 3))
    if len(k) != d or len(spec['entries']) != len(slots):
        raise ValueError('Wrong pairing or number of symmetric tensor entries')
    vals = dict(zip(slots, map(rational,spec['entries'])))
    return compress(k, ((x,vals[tuple(sorted(x))]) for x in product(range(d),repeat=3)))


def contractions(k, tensor):
    d = len(k)
    ids = range(d)
    pairs = list(product(ids,repeat=2))
    def slices(T):
        return [mul(k, [[T[i,j,l] for l in ids] for j in ids]) for i in ids]
    L = slices(tensor)
    # R is the two-rail transfer matrix. One k on the rung and one per rail.
    R = [[sum(k[i][j]*L[i][a][c]*L[j][b][e] for i,j in pairs)
          for c,e in pairs] for a,b in pairs]
    z = {}
    power = eye(d*d)
    for length in range(1,12):
        power = mul(power, R)
        if length >= 3:
            z['P'+str(length)] = trace(power)
    def triangle(L):
        return {(i,j,l): trace(mul(mul(L[i], L[j]), L[l])) for i,j,l in tensor}
    D = triangle(L)
    E = triangle(slices(D))
    z['H'] = sum(tensor[i,j,l]*E[x,y,w]*k[i][x]*k[j][y]*k[l][w]
                 for i,j,l in tensor for x,y,w in tensor)
    return z


def test(spec):
    k,t = prepare(spec)
    z = contractions(k,t)
    return dict(effective_dimension=len(k), all_zero=not any(z.values()),
                first_witness=next((g for g in z if z[g]), None),
                normalized={g:str(v) for g,v in z.items()})


if __name__ == '__main__':
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('file', nargs='?')
    arg.add_argument('--case', choices=sorted(CASES))
    args = arg.parse_args()
    if bool(args.file) == bool(args.case):
        arg.error('Choose a file or --case NAME')
    if args.file:
        with open(args.file) as f:
            spec = json.load(f)
    else:
        spec = CASES[args.case]
    print(json.dumps(test(spec), indent=2))
