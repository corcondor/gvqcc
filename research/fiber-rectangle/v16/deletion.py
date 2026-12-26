"""Exact rational checks for deletion.tex. Python 3; no dependencies."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


class Poly(dict):
    """Three-variable polynomials keyed by exponent triples."""
    def __add__(self, other):
        out = Poly(self)
        for m, c in other.items():
            out[m] = out.get(m, 0) + c
        return out

    def __sub__(self, other):
        return self + (-1) * other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly({m: c * other for m, c in self.items()})
        out = Poly()
        for i, a in self.items():
            for j, b in other.items():
                m = tuple(x + y for x, y in zip(i, j))
                out[m] = out.get(m, 0) + a * b
        return out

    __rmul__ = __mul__


u, v, w = (Poly({m: 1}) for m in [(1, 0, 0), (0, 1, 0), (0, 0, 1)])
x, y, z = u + v + w, v + w, w
s = x + y + z
e = x*y + y*z + z*x
d = x*y*z
Q = 2*s*s*s - 8*s*e + 18*d
assert min(Q.values()) >= 0


def verify(alpha100, contact, ks, goal):
    alpha, t = F(alpha100, 100), F(contact, 10**6)
    A, B, C = F(0), F(1), alpha
    for b, numerator in enumerate(ks, 4):
        k = F(numerator, 10**5)
        assert B > C/(3*b) > 0 and k > 0
        H, G = 2*B + C, (9 + F(6, b))*C
        L, M = H - 8*k, 6*C*(1 + F(1, b)) - 18*k
        D = H*s*e - G*d
        cert = 4*b*b*k*Q*(D + k*Q)
        for a, h, j in [(x, y, z), (y, z, x), (z, x, y)]:
            r = (a - h)*(L*s - M*j)
            cert = cert - a*h*r*r
        assert all(sum(m) == 6 and val >= 0 for m, val in cert.items())
        A, B, C = (A + (2*B/3 - 2*C/(9*b))/b**2,
                   B + (-B + C + C/b + k)/b**2,
                   C + (-(3 + F(2, b))*C + 6*k)/b**2)
    m = 3*t + F(9, 4)*alpha*t*t
    h = F(3, 2)*t*t + F(3, 4)*alpha*t**3 - m*t
    assert F(2, 9) - ((2 + alpha)/3 + m)**2/(4*(2 + alpha)) >= h
    q = 1/(1 + 3*(A - h)/m)
    assert q > F(goal, 10**5)
    print(f'N={4+len(ks)}: A={float(A):.10f}, success >= {q} (~{float(q):.10f})')


if __name__ == '__main__':
    verify(300, 188866, [23408, 6289, 2270], 62205)
    verify(280, 208984, [19716, 5298, 1857, 1059], 60085)
    verify(267, 223299, [17847, 4690, 1607, 1029, 779], 58669)
