"""Checks for seven.tex; Python 3, standard library only.

Rational scalar checks, then independent floating-point matrix reconstructions.
The latter check the formulas, not the proof of global optimality.
"""

from cmath import exp
from fractions import Fraction as F
from math import cos, pi, sqrt


def scalar_checks():
    assert F(15 * 17 - 7**2, 27 * (15 + 17 - 14)) == F(103, 243) > F(5, 12)
    assert 0 < 24 - 21 * F(739, 1000) < 9
    assert (24 - 21 * F(739, 1000))**2 < 72
    # sin(pi/14) = cos(3*pi/7) is in (0, 1/4); its cubic is decreasing there.
    # The cubic follows by summing the seven powers of -exp(3*pi*i/7).
    def cubic(t):
        return 8*t**3 - 4*t**2 - 4*t + 1

    assert cubic(F(22252093, 10**8)) > 0 > cubic(F(22252094, 10**8))

    # f(x) = (2x-y)(x+y)-(y-x) = 4x^2+x-1 - (1-x)y.
    # Both terms being subtracted are positive on the isolating interval.
    def sign_test(x):
        assert 4*x*x + x - 1 > 0 and 0 < x < 1
        return (4*x*x + x - 1)**2 - (1-x)**2 * (1-2*x*x)

    lo, hi = F(476, 1000), F(477, 1000)
    assert sign_test(lo) < 0 < sign_test(hi)
    assert F(738, 1000)**2 < 1-2*hi*hi < 1-2*lo*lo < F(740, 1000)**2
    for _ in range(60):
        mid = (lo + hi) / 2
        if sign_test(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert sign_test(lo) < 0 < sign_test(hi)
    # Bound y by rational bisection against both endpoints.
    yl, yh = F(738, 1000), F(740, 1000)
    for _ in range(40):
        mid = (yl + yh) / 2
        if mid*mid < 1 - 2*hi*hi:
            yl = mid
        elif mid*mid > 1 - 2*lo*lo:
            yh = mid
        else:
            break
    qs = [1 - 1 / (6*y*y - 2 + 4*y) for y in (yl, yh)]
    assert F(76332613, 10**8) < qs[0] < qs[1] < F(76332614, 10**8)
    return float((lo + hi) / 2)


def inner(u, v):
    return sum(a.conjugate() * b for a, b in zip(u, v))


def check_identity(rays, weights):
    assert len(rays) == len(weights)
    for i in range(3):
        for j in range(3):
            entry = sum(w * r[i] * r[j].conjugate() for r, w in zip(rays, weights))
            assert abs(entry - int(i == j)) < 1e-12


def check_orbit(rays, actions, failure, coefficients, peak, omitted):
    n = len(rays)
    assert len(actions) == n
    check_identity(rays, [3/n] * n)
    for j, r in enumerate(rays):
        for k, s in enumerate(rays):
            overlap = (1 if j == k else 2/9 if n == 7 else
                       1/9 if j//2 == k//2 else 7/27)
            assert abs(abs(inner(r, s))**2 - overlap) < 1e-12
    t = 3 / peak
    q = 1 - t/3
    assert q > 0.75 and abs(inner(failure, failure) - 1) < 1e-12
    weights = [(3 - t*g) / n for g in coefficients]
    assert {j for j, w in enumerate(weights) if abs(w) < 1e-12} == omitted
    assert sum(w > 1e-12 for w in weights) == 5
    mean = [0.0] * n
    for act in actions:
        perm = []
        for r in rays:
            matches = [j for j, s in enumerate(rays) if abs(inner(act(r), s)) > 1-1e-12]
            assert len(matches) == 1
            perm.append(matches[0])
        assert sorted(perm) == list(range(n))
        branch = [0.0] * n
        for j, k in enumerate(perm):
            if j not in omitted:
                branch[k] = weights[j]
                mean[k] += weights[j] / n
        check_identity(rays + [act(failure)], branch + [t])
    assert all(abs(m - 3*q/n) < 1e-12 for m in mean)
    print(f'{n} labels: q = {q:.12f}, {n} six-row branches and all means checked')


def seven():
    h = exp(1j * pi / 7)

    def act(k):
        return lambda v: (v[0], h**(2*k)*v[1], h**(6*k)*v[2])

    actions = [act(k) for k in range(7)]
    rays = [a([1/sqrt(3)] * 3) for a in actions]
    failure = tuple(h**j / sqrt(3) for j in (0, 1, 3))
    coeffs = [9 * abs(inner(r, failure))**2 - 2 for r in rays]
    peak = 1 + 2 * sum(cos(k*pi/7) for k in (1, 2, 3))
    check_orbit(rays, actions, failure, coeffs, peak, {0, 1})


def eight(x):
    def act(j, sign):
        def transform(v):
            a, b, c = v
            p, r = [(b, c), (1j*c, 1j*b), (c, -b), (1j*b, -1j*c)][j]
            return a, sign*p, sign*r
        return transform

    z = (sqrt((1+1/sqrt(3))/2), (1+1j)*sqrt((1-1/sqrt(3))/4))
    base = (1/sqrt(3), sqrt(2/3)*z[0], sqrt(2/3)*z[1])
    actions = [act(j, sign) for j in range(4) for sign in (1, -1)]
    rays = [a(base) for a in actions]
    qubits = [a((0, *z))[1:] for a in actions[::2]]
    y = sqrt(1-2*x*x)
    u = [sum(c*r[k] for c, r in zip((0, x, x, -y), qubits)) for k in range(2)]
    failure = (1/sqrt(3), sqrt(2/3)*u[0], sqrt(2/3)*u[1])
    coeffs = [6*abs(inner(r, u))**2 - 2 + sign*4*inner(r, u).real
              for r in qubits for sign in (1, -1)]
    check_orbit(rays, actions, failure, coeffs, 6*y*y - 2 + 4*y, {2, 4, 7})


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O; the checks use assertions.')
    root = scalar_checks()
    seven()
    eight(root)
