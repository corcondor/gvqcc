"""Exact algebra in ternary.tex. Run with Python 3 and SymPy (tested: 1.14.0)."""
from itertools import combinations_with_replacement, product

import sympy as sp


I = range(3)  # e,z,f; the dual index of i is 2-i
slots = list(combinations_with_replacement(I, 3))
G = sp.eye(3)[::-1, :]
b, c, d, g, h = sp.symbols('b c d g h')


def slices(entries):
    """Raise one index of each covariant slice in the Witt basis."""
    def value(i, j, k):
        return entries[tuple(sorted((i, j, k)))]

    return [G * sp.Matrix([[value(i, j, k) for k in I] for j in I]) for i in I]


def equations(a, t, B, C, D, E, H):
    # v=e. B,C,D,E,H denote the current values of b,c,d,g,h.
    tensor = dict(zip(slots, [a, t, B, -2*B, C, D, -2*C, 1-2*D, E, H]))
    L = slices(tensor)
    M = G * sp.Matrix([[sp.trace(X*Y) for Y in L] for X in L])
    assert sp.expand(sp.trace(M)) == 0
    A = M - L[0]
    R = sum((sp.kronecker_product(L[i], L[2-i]) for i in I), sp.zeros(9))
    R2 = (R*R).applyfunc(sp.expand)
    polys = [sp.trace(M*M), sp.trace(A*A), A.det(), sp.trace(R2*R), sp.trace(R2*R2)]
    return tensor, L, [sp.expand(p) for p in polys]


# Certificate for chart II. No Groebner basis algorithm is needed for this
# check: each new polynomial is a combination of earlier ones, and each
# claimed relation is checked by reconstructing its exact division identity.
PAIRS = '''
 1,0   5,4   5,1   3,1   5,3   6,0  10,6  11,7  12,8
11,1  11,9  12,9   8,6  17,10 17,6  19,11 18,12 19,1
18,9  19,9  20,13 20,14 20,16 24,16 28,27 28,14 28,1
28,21 22,10 33,17 34,23 35,24 35,17 35,11 35,12 34,1
40,17 37,26 34,4  43,12 43,26 45,22 45,17 45,1  45,11
47,26 50,41 51,46 51,28 53,28 51,39 51,49 50,24 57,49
53,1  59,49 60,20 61,56 62,43 63,59 64,60 65,61 65,51
65,57 64,17 69,17 64,45 71,45 64,35 72,35 63,55 72,55
76,75 77,70  5,2  79,76 80,77 81,64 82,64 83,65 81,74
85,71
'''


def certificate(polys, relations):
    from sympy.polys.rings import ring
    R, *_ = ring([g, c, b, d], sp.QQ, sp.grevlex)
    rows = []

    def divide(p, divisors):
        if not divisors:
            return p
        quotients, r = p.div(divisors)
        assert p == r + sum(q*f for q, f in zip(quotients, divisors))
        return r

    def ordered():
        return sorted(rows, key=lambda f: R.order(f.LM))

    for p in polys:
        rows.append(divide(R.from_expr(p), rows).monic())
    for pair in PAIRS.split():
        i, j = map(int, pair.split(','))
        x, y = rows[i], rows[j]
        lcm = R.monomial_lcm(x.LM, y.LM)
        diff = (x.mul_monom(R.monomial_div(lcm, x.LM)) -
                y.mul_monom(R.monomial_div(lcm, y.LM)))
        rows.append(divide(diff, ordered()).monic())
    assert len(rows) == 87
    for p in relations:
        assert not divide(R.from_expr(p), ordered())
    print('Chart II: checked all seven ideal membership identities.')


def check():
    # The separating example: covariant eez=fff=1, all other slots zero.
    example = dict(zip(slots, [0, 1, 0, 0, 0, 0, 0, 0, 0, 1]))
    L = slices(example)
    R = sum((sp.kronecker_product(L[i], L[2-i]) for i in I), sp.zeros(9))
    assert R**3 == sp.zeros(9)
    U = slices({(i, j, k): sp.trace(L[i]*L[j]*L[k]) for i, j, k in slots})
    assert sum(example[tuple(sorted((i, j, k)))] * sp.trace(U[2-i]*U[2-j]*U[2-k])
               for i, j, k in product(I, repeat=3)) == 2
    print('Prism counterexample: R^3 = 0 and Z_H = 2.')

    _, _, polys = equations(0, 1, 0, c, d, -5*c**2/3, h)
    P, Q, det, cubic, quartic = polys
    assert sp.expand(Q-P+4*(h+c*(d+1))) == 0
    assert sp.expand((quartic-sp.Rational(5, 6)*P**2+24*c**2).subs(h, -c*(d+1))) == 0
    assert sp.expand(det.subs({h: 0, c: 0})-(2*d-1)*(3*d-1)**3) == 0
    assert all(cubic.subs({h: 0, c: 0, d: sp.Rational(1, n)}) != 0 for n in [2, 3])
    basis = sp.groebner(polys, h, c, d, order='grevlex', domain=sp.QQ)
    assert list(basis) == [1]
    print('a=0, t=1: basis', list(basis))

    tensor, L, polys = equations(1, 0, b, c, d, g, -15*b*d + 6*b - 5*c**2)
    basis = sp.groebner(polys, g, c, b, d, order='grevlex', domain=sp.QQ)
    print('a=1, t=0: basis', list(basis))
    relations = [g**2+121801*b/236196, c*g+sp.Rational(2443, 59049),
                 c**2-49*b/243, b*g+349*c/1701, b*c-28*g/349,
                 b**2+sp.Rational(4, 243), d-sp.Rational(31, 81)]
    assert list(basis) == relations
    certificate(polys, relations)

    def rem(p):
        quotients, r = basis.reduce(sp.expand(p))
        assert sp.expand(p-r-sum(q*f for q, f in zip(quotients, relations))) == 0
        return r

    assert rem(b**2 + sp.Rational(4, 243)) == 0
    # Work modulo the ideal throughout. The three expanded vertices are
    # triangles, and themselves form a triangle around the unexpanded vertex.
    triangle = {(i, j, k): rem(sp.trace(L[i]*L[j]*L[k])) for i, j, k in slots}
    assert list(triangle.values()) == [
        3*b, 6*c/7, sp.Rational(16, 81), -sp.Rational(5, 81), 174*g/349,
        -85*b/324, -24*g/349, -25*b/81, 421*c/567, sp.Rational(650, 19683)]
    U = slices(triangle)
    value = rem(sum(tensor[tuple(sorted((i, j, k)))] *
                    rem(sp.trace(U[2-i]*U[2-j]*U[2-k]))
                    for i, j, k in product(I, repeat=3)))
    print('ten-vertex graph remainder:', value)
    assert value == -5*b/24


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable the checks.')
    check()
