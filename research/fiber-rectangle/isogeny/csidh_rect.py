#!/usr/bin/env python3
"""CSIDH p=419: do the l3/l5 rectangles close at every vertex?  Pure python."""
import random, sys
random.seed(1)
p = 419
inv = lambda a: pow(a % p, p - 2, p)
chi = lambda a: 0 if a % p == 0 else (1 if pow(a % p, (p - 1) // 2, p) == 1 else -1)
rhs = lambda A, x: (x * x * x + A * x * x + x) % p

# ---------- x-only Montgomery arithmetic, (X:Z) ----------
def xDBL(P, a24):
    X, Z = P
    t0 = (X + Z) ** 2 % p; t1 = (X - Z) ** 2 % p; t2 = (t0 - t1) % p
    return (t0 * t1 % p, t2 * (t1 + a24 * t2) % p)
def xADD(P, Q, D):
    XP, ZP = P; XQ, ZQ = Q; XD, ZD = D
    u = (XP - ZP) * (XQ + ZQ) % p; v = (XP + ZP) * (XQ - ZQ) % p
    return (ZD * (u + v) ** 2 % p, XD * (u - v) ** 2 % p)
def ladder(k, P, A):
    a24 = (A + 2) * inv(4) % p
    if k == 0: return (1, 0)
    R0, R1 = P, xDBL(P, a24)
    for b in bin(k)[3:]:
        if b == '1': R0, R1 = xADD(R0, R1, P), xDBL(R1, a24)
        else: R0, R1 = xDBL(R0, a24), xADD(R0, R1, P)
    return R0
isinf = lambda P: P[1] % p == 0
aff = lambda P: P[0] * inv(P[1]) % p

def jinv(A):
    return 256 * pow(A * A - 3, 3, p) * inv(A * A - 4) % p

# ---------- vertices ----------
def count_points(A):
    return p + 1 + sum(chi(rhs(A, x)) for x in range(p))  # includes O and x-coords
verts = []
for A in range(p):
    if (A * A - 4) % p == 0: continue
    if count_points(A) == p + 1:
        verts.append(A)
# random-point check: (p+1)P = O on E and on twist, for 20 random x each
for A in verts:
    for _ in range(20):
        x = random.randrange(1, p)
        assert isinf(ladder(p + 1, (x, 1), A))
N = len(verts)

# class number of Z[sqrt(-p)] : reduced primitive forms of disc -4p
from math import gcd
D = -4 * p
h = 0
for a in range(1, int((abs(D) / 3) ** 0.5) + 1):
    for b in range(-a + 1, a + 1):
        if (b * b - D) % (4 * a): continue
        c = (b * b - D) // (4 * a)
        if c < a: continue
        if c == a and b < 0: continue
        if gcd(gcd(a, abs(b)), c) != 1: continue
        h += 1

# ---------- isogeny action ----------
def kernel_xs(A, l, twist):
    """x-coords of P,2P,...,sP for a point P of order l on E (twist=False) or its twist."""
    for _ in range(1000):
        x = random.randrange(1, p)
        c = chi(rhs(A, x))
        if c == 0 or (c == -1) != twist: continue
        Q = ladder((p + 1) // l, (x, 1), A)
        if isinf(Q): continue
        assert isinf(ladder(l, Q, A))
        a24 = (A + 2) * inv(4) % p
        pts = [Q]
        if l > 3: pts.append(xDBL(Q, a24))
        while len(pts) < (l - 1) // 2:
            pts.append(xADD(pts[-1], Q, pts[-2]))
        return [aff(P) for P in pts]
    raise RuntimeError

def velu_A(A, xs, sign):
    pi = 1; s = 0; st = 0
    for x in xs:
        pi = pi * x % p; s = (s + x) % p; st = (st + inv(x)) % p
    # sign=+1 : formula as written in the brief  A' = (6s - 6st + A) pi^2
    # sign=-1 : Costello-Hisil / CSIDH          A' = (6st - 6s + A) pi^2
    return (sign * (6 * s - 6 * st) + A) * pi * pi % p

def act(A, l, conj=False, sign=-1):
    return velu_A(A, kernel_xs(A, l, conj), sign)

if __name__ == '__main__':
    print("vertices N =", N, " class number h(Z[sqrt(-419)]) =", h)
    print("j=1728 present (A=0)?", 0 in verts, "; j=0 vertices:", [A for A in verts if jinv(A) == 0])
    print("A set closed under A->-A:", all((-A) % p in verts for A in verts))
    for sign, name in [(1, "brief formula (6s-6st+A)pi^2"), (-1, "CH/CSIDH (6st-6s+A)pi^2")]:
        bad = 0; tot = 0
        for A in verts:
            for l in (3, 5):
                for c in (False, True):
                    tot += 1
                    if act(A, l, c, sign) not in verts: bad += 1
        print(f"{name}: images not supersingular {bad}/{tot}")
