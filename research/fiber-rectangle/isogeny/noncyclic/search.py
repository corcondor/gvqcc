import sys
from clgrp import forms, identity, compose, invariants, factorint
from collections import Counter
from multiprocessing import Pool

def power(f, n, D, e):
    r = e
    while n:
        if n & 1: r = compose(r, f, D)
        f = compose(f, f, D); n >>= 1
    return r

def order(f, h, fac, D, e):
    o = h
    for q in fac:
        while o % q == 0 and power(f, o // q, D, e) == e: o //= q
    return o

def struct_fast(D):
    G = forms(D); h = len(G); e = identity(D); fac = factorint(h)
    cnt = Counter(order(f, h, fac, D, e) for f in G)
    return h, invariants(cnt, h)

def isprime(n):
    if n < 2: return False
    d = 2
    while d * d <= n:
        if n % d == 0: return False
        d += 1
    return True

def job(p):
    h, inv = struct_fast(-4 * p)
    h0, inv0 = struct_fast(-p)
    return p, h, inv, h0, inv0

if __name__ == '__main__':
    N = int(sys.argv[1])
    ps = [p for p in range(11, N, 8) if isprime(p)]
    with Pool() as pool:
        res = pool.map(job, ps, chunksize=8)
    with open(f'search_{N}.txt', 'w') as fo:
        for r in res: fo.write(repr(r) + '\n')
    nc = [r for r in res if len(r[2]) >= 2]
    print("primes p=3 mod 8 in [11,%d): %d ; noncyclic cl(-4p): %d" % (N, len(ps), len(nc)))
    print("noncyclic cl(-p):", sum(1 for r in res if len(r[4]) >= 2))
    print("3 | h(-p):", sum(1 for r in res if r[3] % 3 == 0))
    for r in nc[:60]: print(r, "p+1 =", factorint(r[0] + 1))
