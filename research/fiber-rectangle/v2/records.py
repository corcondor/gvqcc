"""Check theorem 12 by two independent paths: record histograms and Choi marginals."""
from itertools import product
from fractions import Fraction as Q
from collections import Counter

from extrema import check


# Branches have a common value map. Nonuniform positive weights need not sum to 1.
WEIGHTS = (1, 2, 1, 3, 1)
BRANCHES = (lambda s, u, v: 0, lambda s, u, v: 4*s, lambda s, u, v: 4*u,
            lambda s, u, v: u+2*u*v, lambda s, u, v: u+2*u*(1-v))


def partitions(n):
    if n == 0:
        yield ()
        return
    for parts in partitions(n-1):
        for i, block in enumerate(parts):
            yield parts[:i]+(block+(n-1,),)+parts[i+1:]
        yield parts+((n-1,),)


def weight(group):
    return sum(WEIGHTS[i] for i in group)


def histogram(i, j, transpose):
    f = BRANCHES[i]
    def value(s, x, y):
        return f(s, y, x) if transpose else f(s, x, y)
    return tuple(tuple(sorted((value(s, a, v)-value(s, b, v)) % (2**j) for v in range(2)))
                 for s, a, b in product(range(2), repeat=3))


def collision(group, j, transpose):
    h = [histogram(i, j, transpose) for i in group]
    count = 0
    for pairs in zip(*h):
        row = Counter()
        for i, pair in zip(group, pairs):
            for d in pair:
                row[d] += WEIGHTS[i]
        count += sum(x*x for x in row.values())
    return Q(count, 8*(2*weight(group))**2)


def reduced_purity_average(group, j, transpose):
    # Represent e^(2 pi i d / 2^j) in Z[X]/(X^4+1), X a primitive eighth root.
    m = 2**j
    total = [0]*4
    rows = list(product(range(2), repeat=2))
    for a in range(m):
        gram = [[[0]*4 for _ in rows] for _ in rows]
        for i in group:
            phase = [[None if s != t else a*(8//m)*BRANCHES[i](s, u, v)
                      for t, v in rows] for s, u in rows]
            if transpose:
                phase = list(zip(*phase))
            for x, y in product(range(4), repeat=2):
                for p, q in zip(phase[x], phase[y]):
                    if p is not None and q is not None:
                        sign, degree = divmod((p-q) % 8, 4)
                        gram[x][y][degree] += WEIGHTS[i]*(1-2*sign)
        for row in gram:
            for coeffs in row:
                for x, y in product(range(4), repeat=2):
                    sign, degree = divmod((x-y) % 8, 4)
                    total[degree] += coeffs[x]*coeffs[y]*(1-2*sign)
    check(total[1:] == [0]*3)
    return Q(2*total[0], m*(8*weight(group))**2)


def run():
    n = len(BRANCHES)
    records = list(partitions(n))
    groups = {g for parts in records for g in parts}
    report = {'partitions': len(records), 'weights': WEIGHTS, 'group_tests': len(groups)*2*3}
    for transpose, side in enumerate(('left', 'right')):
        good = []
        for j in (1, 2, 3):
            C = {g: collision(g, j, transpose) for g in groups}
            for g in groups:
                check(C[g] == reduced_purity_average(g, j, transpose), g, j, side)
            fine = sum(WEIGHTS[i]*C[i,] for i in range(n))
            for parts in records:
                coarse = sum(weight(g)*C[g] for g in parts)
                equal = all(len({histogram(i, j, transpose) for i in g}) == 1 for g in parts)
                check(coarse <= fine and (coarse == fine) == equal, side, parts)
                if j == 3 and equal:
                    good.append(parts)
        report[side] = {'preserving_partitions': len(good), 'minimum_groups': min(map(len, good))}
    return report
