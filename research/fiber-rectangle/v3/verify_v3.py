"""Reproduce Part III, offline. No floating-point comparisons or dependencies."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import json

from analyze import analyze, graph, coordinates, profiles
from stability import assess
from pathlib import Path
from certificates import all_cycles, dimension_check, verify_pairs, require


def check_precision():
    # Test the two modular predicates on all residues, including shifted lifts.
    tested = 0
    for m in range(1, 13):
        q = 1 << m
        for x in range(-q, 2*q):
            a = (x*pow(x*x-1, m, q)) % q
            b = (pow(x, m+1, 2*q)*(x*x-1)) % (2*q)
            require((not a and not b) == (x % q in (0, 1, q-1)), m, x)
            tested += 1
    return tested


def check_first_layer():
    # All Boolean mixed polynomials for these small shapes. A truth table is a
    # bitset; the GF(2) rectangle difference is a linear function of the table.
    cases = []
    for r, l, h, d in [(0, 2, 2, 2), (0, 2, 2, 3), (1, 2, 2, 3), (0, 3, 2, 3),
                        (2, 2, 1, 4), (3, 1, 1, 4), (0, 3, 1, 4)]:
        def J(a): return 2*Q(1, 1 << a)*(1-Q(1, 1 << a))
        lower = min(J(a)*J(b)/2**c for a, b, c in product(range(1, l+1), range(1, h+1), range(r+1))
                    if a+b+c <= d)
        corners = list(product(range(2**r), combinations(range(2**l), 2), combinations(range(2**h), 2)))
        basis = []
        for mask in range(1 << (r+l+h)):
            if not (mask % (2**h) and (mask >> h) % (2**l) and mask.bit_count() <= d):
                continue
            def value(s, i, j):
                x = (((s << l)+i) << h)+j
                return int((mask & x) == mask)
            basis.append(sum((value(s,a,c)^value(s,a,e)^value(s,b,c)^value(s,b,e)) << idx
                             for idx, (s, (a,b), (c,e)) in enumerate(corners)))
        weights = Counter()
        word = 0
        for i in range(1, 1 << len(basis)):  # traverse coefficient vectors in Gray order
            word ^= basis[(i & -i).bit_length()-1]
            weights[word.bit_count()] += 1
        masses = sorted(Q(4*w, 1 << (r+2*l+2*h)) for w in weights)
        require(masses[0] == lower and all(m-lower >= Q(1, 2**(2*d+2)) for m in masses[1:]))
        cases.append({'rlhd': [r,l,h,d], 'tested': sum(weights.values()),
                      'first_two_masses': [str(x) for x in masses[:2]]})
    return cases


def raw_k4():
    # No spanning tree, no Fourier transform. Integrate over 64 clean x 64
    # observed edge assignments and optimize over all partitions of three sums.
    loops = list(all_cycles(4))
    sums = [tuple(sum((-1)**((mask & x).bit_count()) for j, mask in loops if j == length)
                  for length in (3, 4)) for x in range(64)]
    keys = sorted(set(sums))
    require(Counter(sums) == {(-4, 3): 8, (0, -1): 48, (4, 3): 8})
    results = {}
    for p in (Q(0), Q(1, 10), Q(1, 4), Q(1, 2)):
        mass = Counter()
        for x, y in product(range(64), repeat=2):
            d = (x^y).bit_count()
            mass[sums[x], sums[y]] += (1-p)**(6-d)*p**d/64
        def gain(groups):
            z = Q(0)
            for block in groups:
                w = sum(v for (x,y),v in mass.items() if y in block)
                for i, count in enumerate((4,3)):
                    a = sum(v*x[i] for (x,y),v in mass.items() if y in block)
                    z += a*a/(w*count)
            return z
        best = max(gain([[u], [v for v in keys if v != u]]) for u in keys)
        theta = 1-2*p
        require(best == (4*theta**6+3*theta**8)/7)
        reference = [2-gain([keys]), 2-best, 2-gain([[u] for u in keys])]
        for budget, risk in enumerate(reference, 1):
            output = analyze(*graph('k4'), p, budget)
            require(Q(output['total_loss']) == risk)
        results[str(p)] = list(map(str, reference))
    return results


def rectangle_test():
    # K3,3: evaluate every actual rectangle sign directly; long cycles use
    # an independent enumeration over the complete graph, then restrict edges.
    n, edges = graph('k33')
    edge_bits = {e: i for i, e in enumerate(combinations(range(n), 2))}
    allowed = sum(1 << edge_bits[e] for e in edges)
    hexagons = [m for j,m in all_cycles(n) if j == 6 and m & allowed == m]
    direct = Counter()
    for w in product((-1,1), repeat=9):
        mask = sum(1 << edge_bits[e] for e,s in zip(edges,w) if s < 0)
        t4 = sum(w[i*3+k]*w[i*3+l]*w[j*3+k]*w[j*3+l]
                 for (i,j),(k,l) in product(combinations(range(3),2),repeat=2))
        t6 = sum((-1)**((mask & m).bit_count()) for m in hexagons)
        direct[t4,t6] += 1
    for order in (edges, list(reversed(edges))):
        chords, cycles = coordinates(n, order)
        via_tree = profiles(chords, cycles)
        require(direct == {v: 32*m for v,m in via_tree.items()})
    return {str(k): v for k,v in sorted(direct.items())}


if __name__ == '__main__':
    example = json.loads(Path(__file__).with_name('example.json').read_text())
    extremal = assess(**example)
    require(extremal['status'] == 'extremal' and extremal['rectangle_histogram'] == {0: 28, 4: 4})
    require(assess(4, [[[0, 0], [0, 6]]])['status'] == 'nonextremal')
    require(assess(3, [[[2, 3], [4, 5]]])['status'] == 'separable')
    try:
        assess(3, [[[0, 0], [0, 1]]])
    except ValueError as exc:
        require('degree condition' in str(exc))
    else:
        raise AssertionError('admitted odd quadratic coefficient')
    report = {'small_table': extremal, 'graph_dimension': dimension_check(), 'collisions': verify_pairs(),
              'stability_layers': check_first_layer(), 'modular_checks': check_precision(),
              'K4_risk_by_budget': raw_k4(), 'K33_raw_signings': rectangle_test(),
              'K33_two_records': analyze(*graph('k33'), Q(1,10), 2)}
    print(json.dumps(report, indent=2, sort_keys=True))
