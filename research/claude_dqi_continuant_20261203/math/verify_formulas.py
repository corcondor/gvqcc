"""Exhaustive numeric check of F1-F5 over every window (s,k) of the 27 stages
(378 windows) with the real public weights, plus random weights and
heavily degenerate (zero) inputs."""
import random
import sys

from gf import W, mul, inv, peval, padd, pmul, trim
from formulas import run, K, det, prod, F1, F3, F4, lifting

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1203)


def rand_a(k, mode):
    if mode == 0:
        return [rng.randrange(4096) for _ in range(k)]
    if mode == 1:                       # many zeros
        return [rng.randrange(4096) if rng.random() < 0.4 else 0 for _ in range(k)]
    if mode == 2:                       # all zero
        return [0] * k
    if mode == 3:                       # alternate zero
        return [rng.randrange(4096) if i % 2 else 0 for i in range(k)]
    if mode == 4:
        return [rng.randrange(4096) if not i % 2 else 0 for i in range(k)]
    if mode == 5:                       # single nonzero
        r = [0] * k
        r[rng.randrange(k)] = rng.randrange(1, 4096)
        return r
    return [rng.choice([0, 1]) for _ in range(k)]


def pq_samples():
    yield 1, 0
    yield 0, 1
    yield 0, 0
    yield rng.randrange(4096), rng.randrange(4096)


counts = dict(F1=0, detB=0, F3=0, F4=0, F5=0)
TRIALS = 21
for s in range(1, 28):
    for k in range(1, 29 - s):
        e = s + k - 1
        aligned = (s % 2 == 0)           # stages (2i,2i+1) are proportional
        for trial in range(TRIALS):
            mode = trial % 7
            x = rng.randrange(4096)
            w = [peval(W[j], x) for j in range(s, e + 1)]
            a = rand_a(k, mode)
            for p, q in pq_samples():
                Pe, Pe1 = run(a, w, p, q)
                f1p, f1q, (k11, k12, k21, k22) = F1(a, w, p, q)
                assert (Pe, Pe1) == (f1p, f1q), (s, k, trial)
                counts["F1"] += 1
                assert lifting(a, w, p, q, aligned) == (Pe, Pe1), (s, k, trial)
                counts["F5"] += 1
            # determinant identity of the transfer matrix
            d = mul(k11, mul(w[0], k22)) ^ mul(mul(w[0], k12), k21)
            assert d == prod(w), (s, k)
            counts["detB"] += 1
            kk = K(a, w)
            assert F3(a, w) == kk, ("F3", s, k, trial)
            counts["F3"] += 1
            wv = peval(W[s - 1], x) if (s > 1 and not aligned) else rng.randrange(1, 4096)
            if not aligned and s > 1:
                assert wv != 0
            assert F4(a, w, aligned, w_virtual=wv) == kk, ("F4", s, k, trial)
            counts["F4"] += 1
print("windows=378", "trials/window=", TRIALS, counts)

# arbitrary (non-public, arbitrary) weights, including zero weights, for F1/F3
c = 0
for it in range(40000):
    k = rng.randrange(1, 15)
    a = rand_a(k, it % 7)
    w = [rng.randrange(4096) if rng.random() < 0.8 else 0 for _ in range(k)]
    p, q = rng.randrange(4096), rng.randrange(4096)
    assert F1(a, w, p, q)[:2] == run(a, w, p, q)
    assert F3(a, w) == K(a, w)
    c += 1
print("random-weight (incl. zero weights) F1,F3 tests:", c)

# arbitrary proportional pairs with random lambdas for F4/F5
c = 0
for it in range(40000):
    k = rng.randrange(1, 15)
    aligned = bool(it & 1)
    w = []
    if not aligned:
        w.append(rng.randrange(1, 4096))
    while len(w) < k:
        base = rng.randrange(1, 4096)
        w.append(base)
        w.append(mul(base, rng.randrange(1, 4096)))
    w = w[:k]
    a = rand_a(k, it % 7)
    p, q = rng.randrange(4096), rng.randrange(4096)
    assert lifting(a, w, p, q, aligned) == run(a, w, p, q), (it, k, aligned)
    assert F4(a, w, aligned, w_virtual=rng.randrange(1, 4096)) == K(a, w), (it, k, aligned)
    c += 1
print("random proportional-pair F4,F5 tests:", c)

# full polynomial check (X-polynomials, data degrees <=1, initial degrees 6 and 5)
A = [None] + [[rng.randrange(4096), rng.randrange(4096)] for _ in range(27)]
Pm1 = [rng.randrange(4096) for _ in range(6)]
P0 = [rng.randrange(4096) for _ in range(7)]
P = {-1: Pm1, 0: P0}
for j in range(1, 28):
    P[j] = padd(pmul(A[j], P[j - 1]), pmul(W[j], P[j - 2]))
    assert len(P[j]) == j + 7


def Kpoly(i, j):
    if j == i - 1:
        return [1]
    if j == i - 2:
        return []
    k0, k1 = [1], []
    for t in range(i, j + 1):
        k0, k1 = padd(pmul(A[t], k0), pmul(W[t], k1) if t > i else []), k0
    return k0


bad = 0
for s in range(1, 28):
    for e in range(s, 28):
        Pe = padd(pmul(Kpoly(s, e), P[s - 1]), pmul(pmul(W[s], Kpoly(s + 1, e)), P[s - 2]))
        Pe1 = padd(pmul(Kpoly(s, e - 1), P[s - 1]), pmul(pmul(W[s], Kpoly(s + 1, e - 1)), P[s - 2]))
        assert trim(Pe) == trim(P[e]) and trim(Pe1) == trim(P[e - 1]), (s, e)
        k = e - s + 1
        # degrees of the four cores
        assert len(trim(Kpoly(s, e))) == k + 1
        assert len(trim(Kpoly(s + 1, e))) == k
        assert len(trim(Kpoly(s, e - 1))) == k
        assert (len(trim(Kpoly(s + 1, e - 1))) == k - 1) if k >= 2 else True
print("polynomial transfer identity + core degrees (k,k-1,k-1,k-2): all 378 windows PASS")
print("ALL PASS")
