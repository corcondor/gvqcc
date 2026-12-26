"""Small, deterministic checks for fiber rectangles. Python >=3.10, stdlib only."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod
import json


def check(condition, *detail):
    if not condition:
        raise AssertionError(detail)


def masks(n):
    return range(1 << n)


def mobius(values, modulus):
    out = list(values)
    for i in range(len(out).bit_length() - 1):
        bit = 1 << i
        for x in range(len(out)):
            if x & bit:
                out[x] = (out[x] - out[x ^ bit]) % modulus
    return tuple(out)


def normal_forms(n, k):
    q = 1 << k
    span = {(0,) * (1 << n)}
    for y in range(1, 1 << n):
        parity = [(x & y).bit_count() % 2 for x in masks(n)]
        span = {tuple((a + b*d) % q for a, b in zip(vec, parity))
                for vec in span for d in range(q)}
    allowed = [range(0, q, 1 << (i.bit_count()-1)) for i in range(1, 1 << n)]
    observed = {mobius(table, q) for table in span}
    check(observed == set(product([0], *allowed)), n, k)
    return len(span)


def bound(r, l, h, t):
    def change(j):
        s = Q(1, 1 << j)
        return 2*s*(1-s)
    return min(change(a)*change(b)/(1 << c)
               for a, b, c in product(range(1, l+1), range(1, h+1), range(r+1))
               if a+b+c <= t+1)


def histograms(r, l, h, k):
    # Tables for all distinct mixed parts; do not enumerate pure gauge terms.
    q = 1 << k
    points = list(product(masks(r), masks(l), masks(h)))
    terms = [(s, u, v) for s, u, v in points if u and v and
             s.bit_count()+u.bit_count()+v.bit_count() <= k]
    steps = [1 << (sum(i.bit_count() for i in term)-1) for term in terms]
    subsets = [[i for i, term in enumerate(terms)
                if all((a & b) == a for a, b in zip(term, p))] for p in points]
    rectangles = []
    for s, u, x, v, y in product(masks(r), masks(l), masks(l), masks(h), masks(h)):
        def at(i, j):
            return (((s << l) + i) << h) + j
        rectangles.append((at(u, v), at(x, v), at(x, y), at(u, y)))
    for coeff in product(*(range(0, q, step) for step in steps)):
        values = [sum(coeff[i] for i in row) for row in subsets]
        hist = Counter((values[a]-values[b]+values[c]-values[d]) % q
                       for a, b, c, d in rectangles)
        yield gcd(q, *coeff).bit_length()-1, hist


def recover(hist, k):
    # Average roots as polynomials in Z[X]/(X^(2^(j-1))+1), without
    # inspecting valuations. Conjugate terms must cancel exactly.
    probabilities = []
    for j in range(1, k+1):
        half = 1 << (j-1)
        poly = [0]*half
        for a in range(1, 2*half, 2):
            for d, count in hist.items():
                sign, power = divmod((a*d) % (2*half), half)
                poly[power] += (1-2*sign)*count
        check(not any(poly[1:]))
        gap = 1-Q(poly[0], half*hist.total())
        probabilities.append((gap-sum(probabilities))/2)
    probabilities.append(1-sum(probabilities))
    return probabilities


def sweep(r, l, h, k):
    summary = {}
    q = 1 << k
    for t, hist in histograms(r, l, h, k):
        check(gcd(q, *hist) == (1 << t), t, hist)
        direct = [Q(0)]*(k+1)
        for d, count in hist.items():
            direct[gcd(q, d).bit_length()-1] += Q(count, hist.total())
        check(recover(hist, k) == direct, hist)
        if t == k:
            check(set(hist) == {0})
            continue
        mass = Q(sum(n for z, n in hist.items() if z >> t & 1), hist.total())
        minimum = bound(r, l, h, t)
        check(mass >= minimum, t, hist)
        # Equality in full-precision gap iff minimum odd mass AND every nonzero
        # angle is a nearest neighbour of zero. Exact, even for irrational cos.
        tight = mass == minimum and set(hist) <= {0, 1 << t, q-(1 << t)}
        rec = summary.setdefault(str(t), {'cases': 0, 'min_mass': str(minimum), 'tight': 0})
        rec['cases'] += 1
        rec['tight'] += int(tight)
    check(set(summary) == {str(t) for t in range(1, k)})
    check(all(rec['tight'] for rec in summary.values()))
    return summary


def gram_purity(edges):
    # Start with actual (input,output) labels, not pre-split fibers. Signs only.
    rows = defaultdict(dict)
    for left, right, sign in edges:
        check(right not in rows[left])
        rows[left][right] = sign
    trace = sum(sum(z*b.get(j, 0) for j, z in a.items())**2
                for a in rows.values() for b in rows.values())
    return Q(trace, len(edges)**2)


def forest(n, links):
    # F(s,u;v)=(s,u;v+s*e_1), f=4*s*(u^T Cartan v mod 2), k=3.
    adjacency = [sum(1 << (a+b-i) for a, b in links if i in (a, b)) for i in range(n)]
    images = {tuple((v & row).bit_count() % 2 for row in adjacency) for v in masks(n)}
    match = max(len(chosen) for flags in masks(len(links))
                for chosen in [[e for j, e in enumerate(links) if flags >> j & 1]]
                if len({i for e in chosen for i in e}) == 2*len(chosen))
    check(len(images) == 4**match)
    edges = []
    for s, u, v in product(range(2), masks(n), masks(n)):
        cross = sum(((u >> a & 1)*(v >> b & 1) + (u >> b & 1)*(v >> a & 1))
                    for a, b in links)
        edges.append((((s, u), (s, u)), (v, v ^ s), (-1)**(s*cross)))
    purity = gram_purity(edges)
    check(purity == (1+Q(1, 4**match))/4)
    return {'matching': match, 'image_size': len(images), 'purity': str(purity)}


def three_bits():
    edges = [(((s, u), (s, u)), (v, v ^ s), (-1)**(s*u*v))
             for s, u, v in product(range(2), repeat=3)]
    purity = gram_purity(edges)
    check(purity == Q(3, 8))
    return str(purity)


def smith8():
    out = {}
    for m in range(8):
        image = {((4*x) % 8, (m*x+4*y) % 8) for x, y in product(range(8), repeat=2)}
        g = gcd(4, m)
        expected = prod(8//gcd(d, 8) for d in (g, 16//g))
        hist = Counter()
        for x, y, u, v in product(range(8), range(8), range(0, 8, 2), range(0, 8, 2)):
            xx, yy = (x+u) % 8, (y+v) % 8
            hist[m*(x*y-xx*y+xx*yy-x*yy) % 8] += 1
        check(set(hist) <= {0, 4})
        purity = Q(hist[0]-hist[4], 4*hist.total())
        check(len(image) == expected and purity == Q(1, expected))
        out[str(m)] = {'rank': expected, 'purity': str(purity), 'pi_count': hist[4]}
    return out


def main():
    sizes = [(0, 1, 1, 2), (1, 1, 1, 3), (0, 2, 1, 3), (0, 2, 2, 3),
             (1, 2, 1, 3), (2, 1, 1, 4), (1, 2, 1, 4)]
    report = {
        'forms_nk': {str((n, k)): normal_forms(n, k) for n, k in [(2, 3), (3, 2), (3, 3)]},
        'mixed_nonzero_rlhk': {str(d): sweep(*d) for d in sizes},
        'three_bit_purity': three_bits(), 'mod8': smith8(),
        'A4': forest(4, [(0, 1), (1, 2), (2, 3)]),
        'D4': forest(4, [(0, 1), (0, 2), (0, 3)])}
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
