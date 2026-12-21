"""Exact finite examples for walk.tex. No numerical optimization or third-party packages."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb


def factor(n, m):
    return Q(n - m, m * (n - 1))


def subset_tests():
    for n in range(2, 10):
        for m in range(1, n + 1):
            counts = [[0] * n for _ in range(n)]
            for s in combinations(range(n), m):
                for i in s:
                    for j in s:
                        counts[i][j] += 1
            for i in range(n):
                for j in range(n):
                    cov = Q(counts[i][j], comb(n, m) * m**2) - Q(1, n**2)
                    assert cov == factor(n, m) * (Q(int(i == j), n) - Q(1, n**2))


def three_labels():
    # Arithmetic in Q[s]/(s^2-5), evaluating s at the positive root.
    def mul(x, y):
        a, b = x
        c, d = y
        return (a * c + 5 * b * d, a * d + b * c)

    def add(*xs):
        return tuple(map(sum, zip(*xs)))

    zero = (0, 0)
    half = (Q(1, 2), 0)
    q = (Q(3, 4), Q(-1, 4))
    r = (Q(1, 8), Q(1, 8))
    x = (Q(-1, 2), Q(1, 2))
    y = (Q(3, 2), Q(-1, 2))
    law = [(q, (zero, half, half)), (r, (x, zero, y)), (r, (x, y, zero))]
    p = (Q(1, 2), Q(1, 4), Q(1, 4))
    assert add(q, r, r) == (1, 0)
    assert all(add(*w) == (1, 0) for _, w in law)
    for i in range(3):
        assert add(*(mul(t, w[i]) for t, w in law)) == (p[i], 0)
        for j in range(3):
            mean_pair = p[i] * p[j]
            cov = add((-mean_pair, 0), *(mul(t, mul(w[i], w[j])) for t, w in law))
            assert cov == mul((-2, 1), (int(i == j) * p[i] - mean_pair, 0))
    assert 4 < 5 < Q(9, 4)**2  # 0 < sqrt(5)-2 < 1/4


def examples():
    # Frobenius pairing of qubit projectors in Bloch coordinates.
    signs = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    for u, v in combinations(signs, 2):
        overlap = Q(1, 2) + Q(sum(a * b for a, b in zip(u, v)), 6)
        assert (1 + overlap) / 2 == Q(2, 3)
    # For normalized edge rays, squared error at an equal-weight subset
    # is r^2 times mean squared Gram entry on the subset, minus r.
    for n in range(3, 10):
        for rank, off in [(n, 0), (n - 1, Q(-1, n - 1))]:  # tree, cycle
            for m in range(2, n):
                error = Q(rank**2, m) * (1 + (m - 1) * off**2) - rank
                assert error == rank * (rank - 1) * factor(n, m)
    edges = list(combinations(range(4), 2))
    matchings = [(e, f) for e, f in combinations(edges, 2) if set(e).isdisjoint(f)]
    assert len(matchings) == 3
    assert all(sum(e in pair for pair in matchings) == 1 for e in edges)
    assert Q(9, 2) - 3 == Q(3, 2) < 6 * factor(6, 2) == Q(12, 5)


if __name__ == '__main__':
    subset_tests()
    three_labels()
    examples()
    print('Exact checks passed: uniform covariance (N=2..9), three labels, qubit, trees, cycles, K4.')
