"""Independent enumeration of mixed tables and the affine-flat classification.

Integers only. A table is in (s,u,v) order, v fastest. A mask represents a
linear form over F_2; polynomial coefficients, in contrast, are integers mod q.
"""
from itertools import combinations, product
from math import gcd, prod
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter


def check(ok, *info):
    if not ok:
        raise AssertionError(info)


def space(m):
    return range(2**m)


def dot(i, j):
    return (i & j).bit_count() % 2


def flat_count(m, a):
    return 2**a * prod(2**m-2**i for i in range(a)) // prod(2**a-2**i for i in range(a))


@lru_cache(None)
def flats(m, a):
    # Form every set of simultaneous level equations of the required size.
    found = set()
    for rows in combinations(range(1, 2**m), a):
        for rhs in product(range(2), repeat=a):
            S = tuple(x for x in space(m) if tuple(dot(x, y) for y in rows) == rhs)
            if len(S) == 2**(m-a):
                found.add(S)
    check(len(found) == flat_count(m, a), m, a)
    return sorted(found)


def partitions(m, a):
    return {tuple(int((x in S) != (0 in S)) for x in space(m)) for S in flats(m, a)}


def signs(S, r, depth):
    if depth == 1:
        return {(1,)*len(S)}
    return {tuple((-1)**(dot(x, y)+bit) for x in S)
            for y in space(r) for bit in (0, 1)}


def shape(r, left, right, t):
    c = min(r, t-1)
    n = min(left+right, t+1-c)
    a0, a1 = max(1, n-right), min(left, n-1)
    ends = {(a0, n-a0), (a1, n-a1)}
    span = max(abs(a-b) for a, b in ends)
    return c, sorted((a, b) for a, b in ends if abs(a-b) == span)


def predicted(r, left, right, k, t):
    c, pairs = shape(r, left, right, t)
    d = r-c
    sign_count = 1 if k-t == 1 else 2**(d+1)

    def part_count(m, j):
        return flat_count(m, j) // (2 if j == 1 else 1)
    count = flat_count(r, c)*sign_count*sum(part_count(left, a)*part_count(right, b)
                                           for a, b in pairs)
    found = set()
    for S in flats(r, c):
        for sig in signs(S, r, k-t):
            f = dict(zip(S, sig))
            for a, b in pairs:
                for A, B in product(partitions(left, a), partitions(right, b)):
                    found.add(tuple((2**t*f.get(s, 0)*x*y) % (2**k)
                                    for s, x, y in product(space(r), A, B)))
    check(len(found) == count, 'formula', r, left, right, k, t, count, len(found))
    return found


def jfun(a):
    p = Q(1, 2**a)
    return 2*p*(1-p)


def shape_test(r, left, right, t):
    scores = {(c, a, b): jfun(a)*jfun(b)/2**c
              for c, a, b in product(range(r+1), range(1, left+1), range(1, right+1))
              if c+a+b <= t+1}
    m = min(scores.values())
    c, ends = shape(r, left, right, t)
    check({(c, a, b) for a, b in ends} == {key for key, v in scores.items() if v == m},
          'shape', r, left, right, t)
    return m


def sweep(r, left, right, k, start=1):
    """All mixed coefficient vectors divisible by 2**start, including zero."""
    q = 2**k
    indices = list(space(r+left+right))
    terms = [i for i in indices if (i % 2**right) and ((i >> right) % 2**left)
             and i.bit_count() <= k]
    ranges = [range(0, q, 2**max(start, i.bit_count()-1)) for i in terms]
    evaluate = [[j for j, m in enumerate(terms) if i & m == m] for i in indices]
    # Only distinct unordered row and column pairs needed. Each has 4 orientations.
    corners = []
    for s, (u, x), (v, y) in product(space(r), combinations(space(left), 2),
                                      combinations(space(right), 2)):
        i = ((s << left)+u) << right
        j = ((s << left)+x) << right
        corners.append((i+v, j+v, j+y, i+y))
    expected = {t: predicted(r, left, right, k, t) for t in range(start, k)}
    targets = {t: shape_test(r, left, right, t)*2**(r+2*left+2*right)/4 for t in expected}
    seen = Counter()
    tight = Counter()
    for cs in product(*ranges):
        t = gcd(q, *cs).bit_length()-1
        if t == k:
            continue
        seen[t] += 1
        table = tuple(sum(cs[j] for j in idx) % q for idx in evaluate)
        nonzero = odd = 0
        closest = True
        for a, b, c, d in corners:
            z = (table[a]-table[b]+table[c]-table[d]) % q
            if z:
                nonzero += 1
                odd += (z >> t) & 1
                closest &= min(z, q-z) == 2**t
        check(odd >= targets[t] and nonzero > 0, 'lower bound', cs)
        if closest and odd == targets[t]:
            check(table in expected[t], 'unclassified', cs, table)
            expected[t].remove(table)
            tight[t] += 1
    check(not any(expected.values()), 'missing', r, left, right, k)
    return {'rlhk': [r, left, right, k], 'min_t': start,
            'layers': {str(t): [seen[t], tight[t]] for t in sorted(seen)}}


V1 = [(0, 1, 1, 2), (1, 1, 1, 3), (0, 2, 1, 3), (0, 2, 2, 3),
      (1, 2, 1, 3), (2, 1, 1, 4), (1, 2, 1, 4)]
EXTRA = [(3, 1, 1, 4), (0, 2, 2, 4, 3), (0, 3, 1, 4), (0, 3, 2, 3, 2)]


def run():
    grid = list(product(range(6), range(1, 7), range(1, 7), range(1, 12)))
    for args in grid:
        shape_test(*args)
    report = {'shape_tests': len(grid), 'counts_per_layer': ['nonzero', 'equal_and_classified']}
    for name, cases in [('v1', V1), ('extra', EXTRA)]:
        rows = [sweep(*case) for case in cases]
        total = [sum(z[i] for row in rows for z in row['layers'].values()) for i in (0, 1)]
        if name == 'v1':
            check(total == [12707, 145])
        report[name] = {'cases': rows, 'totals': total}
    return report


@lru_cache(None)
def affine(m):
    maps = []
    for rows in product(space(m), repeat=m):
        p = [sum(dot(y, x) << i for i, y in enumerate(rows)) for x in space(m)]
        if len(set(p)) == len(p):
            maps.extend(tuple(y ^ shift for y in p) for shift in space(m))
    return maps


def orbit_test():
    results = []
    for dims, target in [((0, 2, 2, 3, 2), 2), ((3, 1, 1, 4, 2), 56),
                         ((0, 2, 2, 5, 3), 2)]:
        r, left, right, k, t = dims
        remaining = predicted(*dims)
        sizes = []
        while remaining:
            g = next(iter(remaining))
            orbit = set()
            for U, V in product(affine(left), affine(right)):
                def recenter(s, u, v):
                    def val(i, j):
                        return g[(((s << left)+i) << right)+j]
                    return (val(u, v)-val(u, V[0])-val(U[0], v)+val(U[0], V[0])) % (2**k)
                orbit.add(tuple(recenter(s, u, v) for s, u, v in product(space(r), U, V)))
            check(orbit <= remaining, dims)
            remaining.difference_update(orbit)
            sizes.append(len(orbit))
        check(len(sizes) == target, dims, sizes)
        results.append({'rlhkt': dims, 'orbits': len(sizes), 'size_histogram': dict(Counter(sizes))})
    return results
