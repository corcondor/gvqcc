#!/usr/bin/env python3
"""Exact positivity checks for the one-zero family, standard library only."""
from fractions import Fraction as F
from math import comb

# One record per positivity assertion, for the reproducible totals in family.tex.
checks = []


class Poly(dict):
    # Bivariate polynomials in r,k; coefficients indexed by (degree r, degree k).
    def __add__(self, other):
        p = Poly(self)
        if not isinstance(other, Poly):
            other = {(0, 0): other}
        for ij, c in other.items():
            p[ij] = p.get(ij, 0) + c
            if not p[ij]:
                del p[ij]
        return p

    __radd__ = __add__

    def __mul__(self, other):
        p = Poly()
        if not isinstance(other, Poly):
            other = {(0, 0): other}
        for (i, j), a in self.items():
            for (k, l), b in other.items():
                key = i+k, j+l
                p[key] = p.get(key, 0) + a*b
                if not p[key]:
                    del p[key]
        return p

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return (-self)+other


def pullback(p, axis, lo, hi):
    """Clear denominators in x -> (lo+hi*x)/(1+x) or lo+x if hi=None."""
    n = max(ij[axis] for ij in p)
    out = Poly()
    for ij, c in p.items():
        a = ij[axis]
        b = 0 if hi is None else n-a
        for i in range(a+1):
            d = c*comb(a, i)*lo**(a-i)*(1 if hi is None else hi**i)
            for j in range(b+1):
                key = (ij[0], i+j) if axis else (i+j, ij[1])
                out[key] = out.get(key, 0) + d*comb(b, j)
    return out


def positive(p, lo, hi, left=0, right=0):
    # The highest-degree coefficients also cover the closed right endpoints.
    t = pullback(pullback(p, 0, lo, hi), 1, left, right)
    n = max(i for i, j in t)
    m = max(j for i, j in t)
    checks.append((n+1)*(m+1))
    for i in range(n+1):
        for j in range(m+1):
            assert t.get((i,j), 0) > 0, (i,j,n,m,lo,hi,left,right)


r = Poly({(1,0): 1})
k = Poly({(0,1): 1})
u = r*r
D = 1+u
q = F(74706819, 100000000)
r0 = F(13371012, 10000000)
r1 = F(9, 5)
k0 = F(10695, 10000)
k1 = F(31, 20)


def triple(lo, hi, C, B, sign):
    # c=C/B, d=N/L, z=Z/(BL), h=H/(BZ).
    L = sign*((u*u-u-1)*D*B + (1-u*u*u)*C)
    N = sign*D*((u-1)*D*B - (u*u+u-1)*C)
    Z = D*B*L - C*L - u*B*N
    H = (D*B-u*C)*Z - u*C*C*L
    for p in (C, L, N, Z, H-2*r*C*N*B, H*L+C*Z*L+N*B*Z-3*q*B*Z*L):
        positive(p, lo, hi)


def arc():
    # S, T, W below are the paper's numerators, with denominator uL.
    L = k+r+u*u*k+u*r*k*k-u*k
    A = D*D-3*q*u
    N = k*A
    S = D*L-(k+r)*A
    T = u*(D*L-(u+r*k)*N)
    W = D*u*L-S-u*T
    m = r*k*S
    n = r*T
    P = 4*r*k*N*W*u
    for p in (L,N,S,T,W,4*m*m-P,4*n*n-P,P-n*n):
        positive(p,r0,r1,1,k1)
    positive(P-m*m,r0,r1,1,F(23,20))
    positive(n-m,r0,r1,1,1)
    positive(m-n,r0,r1,F(23,20),F(23,20))
    positive(m*m-P,r0,r1,k1,k1)
    positive(3*P-4*(m*m-m*n+n*n),r0,r1,k0,k0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run without -O')
    triple(1,r0,F(61036,100000)+F(11,20)*(r-r0),1,-1)
    triple(r1,None,2*r-1,2*r,1)
    arc()
    assert len(checks) == 25 and sum(checks) == 870
    print(f'{len(checks)} inequalities, {sum(checks)} positive coefficients, q >= {q}')
