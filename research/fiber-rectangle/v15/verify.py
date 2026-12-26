#!/usr/bin/env python3
"""Standalone exact qutrit certificate checker. Run with Python 3, no packages."""
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from pathlib import Path


# a+b omega, omega^2 = -1-omega
class E(tuple):
    def __new__(cls, a, b=0):
        return super().__new__(cls, (a, b))

    def __add__(self, other):
        a, b = self
        c, d = other
        return E(a+c, b+d)

    def __mul__(self, other):
        a, b = self
        c, d = other
        return E(a*c-b*d, a*d+b*c-b*d)

    def bar(self):
        a, b = self
        return E(a-b, -b)

    def real(self):
        assert self[1] == 0
        return self[0]


R = range(3)
translations = list(product(R, repeat=2))
roots = [E(1), E(0, 1), E(-1, -1)]


def ray(r, s, first, second):
    x = [E(0), E(first), second*roots[s]]
    return x[-r:] + x[:-r]


def frame(first, second):
    return [ray(*rs, first, second) for rs in translations]


def inner(x, y):
    return sum((a.bar()*b for a, b in zip(x, y)), E(0))


def matrix(data):
    a, b, c, d, e, f, g, h, k = data
    u, v, w = E(d, e), E(f, g), E(h, k)
    return [[E(a), u, v], [u.bar(), E(b), w], [v.bar(), w.bar(), E(c)]]


def minor(A, n):
    value = E(0)
    for p in permutations(range(n)):
        sign = (-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        term = E(sign)
        for i in range(n):
            term *= A[i][p[i]]
        value += term
    return value.real()


def translate(i, a, b):
    r, s = divmod(i, 3)
    return 3*((r+a) % 3) + (s+b) % 3


def check(name, X, D, target):
    if not __debug__:
        raise RuntimeError('run without -O')
    print(name)
    assert all(inner(x, x) == E(D) for x in X)
    for i, j in product(R, repeat=2):
        total = sum((x[i]*x[j].bar() for x in X), E(0))
        assert total == E(3*D*(i == j))
    # The Gram matrix of unnormalized ray projectors has full rank.
    G = [[Fraction((z*z.bar()).real()) for z in (inner(x, y) for y in X)] for x in X]
    for k in range(9):
        assert G[k][k] > 0
        for i in range(k+1, 9):
            scale = G[i][k]/G[k][k]
            G[i] = [a-scale*b for a, b in zip(G[i], G[k])]
    # Z^b then X^a gives the translated ray up to an overall phase.
    for a, b in translations:
        for i, x in enumerate(X):
            y = [x[j]*roots[(b*j) % 3] for j in R]
            y = y[-a:] + y[:-a]
            assert any(y == [z*c for z in X[translate(i, a, b)]] for c in roots)
    certificates = json.loads(Path(__file__).with_name(name).read_text())
    assert len(certificates) == 14
    covered, minors, gaps, bounds = set(), [], [], []
    for labels, data in certificates:
        assert all(type(v) is int for v in labels+data)
        assert labels == sorted(set(labels)) and len(labels) == 5 and 0 <= min(labels) <= max(labels) < 9
        for a, b in translations:
            covered.add(tuple(sorted(translate(i, a, b) for i in labels)))
        Y = matrix(data)
        minors.append([minor(Y, k) for k in (1, 2, 3)])
        assert min(minors[-1]) > 0
        trace = sum(data[:3])
        for i in labels:
            x = X[i]
            q = inner(x, [inner([z.bar() for z in row], x) for row in Y]).real()
            gaps.append(3*target.numerator*q-target.denominator*D*trace)
            assert gaps[-1] > 0
            bounds.append(Fraction(D*trace, 3*q))
    assert covered == set(combinations(range(9), 5))
    assert max(bounds) < target
    print(f'{len(covered)} supports, min leading minors {list(map(min, zip(*minors)))}, '
          f'min gap {min(gaps)}, q <= {max(bounds)} < {target}')



def lower(X):
    # Weights (a, b, b, c, d) on labels (0, 1, 2, 3, 6).
    r = Fraction(2011, 1504)
    u = r*r
    D = 1+u
    c = Fraction(61036, 100000)
    d = D*((u-1)*D - (u*u+u-1)*c)/((u*u-u-1)*D + (1-u**3)*c)
    z = D - c - u*d
    h = D - u*c - u*c*c/z
    a, b = (h-2*r*c*d/z)/3, (h+r*c*d/z)/3
    weights = [a, b, b, c, 0, 0, d, 0, 0]
    assert z > 0 and min(weights) >= 0
    # Show D*F = vv^*/z by checking every matrix entry.
    v = [z, -r*d, -r*c]
    for i, j in product(R, repeat=2):
        A = sum((E(Fraction(w, 1504**2))*x[i]*x[j].bar() for w, x in zip(weights, X)), E(0))
        assert A + E(v[i]*v[j]/z) == E(D*(i == j))
    assert sum(weights)/3 > Fraction(74706819, 100000000)
    print('rank-one failure: q > 0.74706819')


if __name__ == '__main__':
    check('wh.json', frame(7, E(-6,-2)), 77, Fraction(3,4))
    second = frame(2011, E(1504))
    check('strong.json', second, 2011**2+1504**2, Fraction(74706820,100000000))
    lower(second)
