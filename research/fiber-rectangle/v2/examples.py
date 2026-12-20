"""Tests outside the complete, constant-amplitude, single-unitary setting."""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

from extrema import check, flat_count


def gram(w):
    return [[sum(a*b for a, b in zip(x, y)) for y in w] for x in w]


def trace2(g):
    return sum(a*a for row in g for a in row)


def trace3(g):
    return sum(g[i][j]*g[j][k]*g[k][i] for i, j, k in product(range(len(g)), repeat=3))


def cycles():
    """Every simple 4/6-cycle of K_3,3 is two disjoint perfect matchings on its vertices."""
    for length in [2, 3]:
        for rows, cols in product(combinations(range(3), length), repeat=2):
            for p, q in combinations(permutations(cols), 2):
                if all(x != y for x, y in zip(p, q)):
                    yield [3*i+j for t in (p, q) for i, j in zip(rows, t)]


def sparse():
    loops = list(cycles())
    check(Counter(map(len, loops)) == {4: 9, 6: 6})
    switches = {tuple(a*b for a in left for b in right)
                for left, right in product(product((-1, 1), repeat=3), repeat=2)}
    counts = Counter()
    for w in product((-1, 0, 1), repeat=9):
        if not any(w):
            continue
        # Test gauge equivalence independently, by all vertex sign assignments.
        trivial = any(all(x == 0 or x == y for x, y in zip(w, p)) for p in switches)
        neg = Counter(len(c) for c in loops if prod(w[i] for i in c) == -1)
        check(trivial == (not neg), w)
        g = gram([w[i:i+3] for i in range(0, 9, 3)])
        g0 = gram([list(map(abs, w[i:i+3])) for i in range(0, 9, 3)])
        # Omit common normalisation (number of edges)^m on both sides.
        check(trace2(g0)-trace2(g) == 8*neg[4], w)
        if not neg[4]:
            check(trace3(g0)-trace3(g) == 12*neg[6], w)
        counts['balanced' if trivial else 'first_at_2' if neg[4] else 'first_at_3'] += 1

    # Permute diagonal input cells cyclically; the three shifted outputs give
    # isolated edges, the six off-diagonal cells a chordless hexagon.
    traces = []
    for sign in [1, -1]:
        w = [[0]*9 for _ in range(9)]
        for i, j in product(range(3), repeat=2):
            a, b = (i, j) if i != j else ((i+1) % 3, (j+1) % 3)
            w[3*i+a][3*j+b] = sign if (i, j) == (0, 1) else 1
        g = gram(w)
        traces.append([Q(trace2(g), 9**2), Q(trace3(g), 9**3)])
    check(traces[0][0] == traces[1][0] and traces[0][1]-traces[1][1] == Q(4, 243))
    return {'ternary_3x3_nonempty': dict(counts), 'nonlinear_F_traces_2_3':
            [[str(v) for v in row] for row in traces]}


def reduced(w):
    # Row/column order (s,u),(s,v). Unnormalised marginal purity uses divisor 8^2.
    mat = [[w[4*s+2*u+v] if s == t else 0 for t, v in product(range(2), repeat=2)]
           for s, u in product(range(2), repeat=2)]
    return tuple(tuple(x for row in gram(m) for x in row) for m in (mat, list(zip(*mat))))


def factored_pair(a, b):
    # A rank-one sign table per label with a common within-block ray.
    return all(a[i]*a[i+3] == a[i+1]*a[i+2] and
               len({a[j]*b[j] for j in range(i, i+4)}) == 1 for i in (0, 4))


def channel_metrics(a, b, ma, mb):
    data = []
    for x, y in zip(ma, mb):
        pooled = 1-Q(2*sum((i+j)**2 for i, j in zip(x, y)), 16**2)
        recorded = 1-Q(sum(i*i+j*j for i, j in zip(x, y)), 8**2)
        loss = Q(sum((i-j)**2 for i, j in zip(x, y)), 2*8**2)
        check(pooled-recorded == loss and recorded >= 0)
        data.append((recorded, pooled))
    purity = (1+Q(sum(i*j for i, j in zip(a, b)), 8)**2)/2
    check((data[0][1] == data[1][1] == 0) == factored_pair(a, b), a, b)
    check((purity == 1) == (len({i*j for i, j in zip(a, b)}) == 1))
    return (*data[0], *data[1], purity)


def channels():
    marginals = {w: reduced(w) for w in product((-1, 1), repeat=8)}
    counts = Counter()
    for a, b in combinations_with_replacement(marginals, 2):
        _, left, _, right, purity = channel_metrics(a, b, marginals[a], marginals[b])
        counts['pairs'] += 1
        if left == right == 0:
            counts['zero_both'] += 1
            if purity < 1:
                counts['zero_both_but_mixed'] += 1
    identity = (1,)*8
    samples = {}
    for name, fn in [('I', lambda s, u, v: 0), ('Zu', lambda s, u, v: u),
                     ('Zv', lambda s, u, v: v), ('Zs', lambda s, u, v: s),
                     ('CZuv', lambda s, u, v: u*v)]:
        x = tuple((-1)**fn(*point) for point in product(range(2), repeat=3))
        samples[name] = list(map(str, channel_metrics(identity, x, marginals[identity], marginals[x])))
    return {'counts': dict(counts), 'columns': ['L_record', 'L_pool', 'R_record', 'R_pool', 'Choi_purity'],
            'equal_mix_with_I': samples}


# R datasets::HairEyeColor, aggregated over the third dimension (see APPLICATIONS.md).
HAIR = ['Black', 'Brown', 'Red', 'Blond']
EYE = ['Brown', 'Blue', 'Hazel', 'Green']
TABLE = [[68, 20, 15, 5], [119, 84, 54, 29], [26, 17, 14, 14], [7, 94, 10, 16]]


def empirical():
    with localcontext() as ctx:
        ctx.prec = 60
        n = sum(map(sum, TABLE))
        check(n == 592)
        w = [[(D(x)/n).sqrt() for x in row] for row in TABLE]
        g = gram(w)
        gap = 1-trace2(g)
        contributions = []
        for (i, j), (k, l) in product(combinations(range(4), 2), repeat=2):
            term = 2*(w[i][k]*w[j][l]-w[i][l]*w[j][k])**2
            contributions.append((term, [HAIR[i], HAIR[j]], [EYE[k], EYE[l]]))
        check(abs(sum(v[0] for v in contributions)-gap) < D('1e-55'))
        # Positive Gram matrix: min/max (Gx)_i/x_i enclose its largest eigenvalue
        # in exact arithmetic. Here they are a convergence check, not interval arithmetic.
        x = [D(1)]*4
        for _ in range(60):
            y = [sum(a*b for a, b in zip(row, x)) for row in g]
            ratios = [b/a for a, b in zip(x, y)]
            x = y
        check(max(ratios)-min(ratios) < D('1e-48'))
        h2 = 1-(sum(ratios)/4).sqrt()
        fmt = lambda z: format(z, '.12f')
        return {'n': n, 'gap': fmt(gap), 'min_H2_product': fmt(h2), 'top_three': [
            {'hair': a, 'eye': b, 'term': fmt(val), 'share': fmt(val/gap)}
            for val, a, b in sorted(contributions, reverse=True)[:3]]}


def run():
    return {'sparse': sparse(), 'channels': channels(), 'contingency': empirical(),
            'large_formula_only': flat_count(10, 3)*2**8*63**2}
