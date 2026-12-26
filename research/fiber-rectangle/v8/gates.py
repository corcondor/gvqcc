"""Generate ordinary parity-star graphs and contract the path of gates exactly.

python3 gates.py 4   # zero-based edges and a decomposition of a 26-vertex pair
"""
import json
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, prod
from collections import Counter
from fractions import Fraction


def route(r):
    if r < 4:
        raise ValueError('r >= 4 required')
    pairs = set(combinations(range(r), 2))
    if r < 6:
        a, b = [(0, 1), (2, 3)], [(0, 2), (1, 3)]
        return [a]+[[p] for p in sorted(pairs-set(a+b))]+[b]
    n = r if r % 2 else r-1
    rounds = [[tuple(sorted(((i-j) % n, (i+j) % n))) for j in range(1, (n+1)//2)]
              + ([(i, n)] if n != r else []) for i in range(n)]
    assert set.union(*map(set, rounds)) == pairs
    middle = []

    def cross(a, b):
        e = a.pop()
        f = next(x for x in b if not set(x) & set(e))
        b.remove(f)
        middle.append([e, f])

    if r//2 % 2 == 0:
        cross(*rounds[:2])
    else:
        for i in range(2, n-1, 2):
            cross(rounds[i], rounds[i+1])
    ends = [[z.pop() for _ in range(3)] for z in rounds[:2]]
    for z in rounds:
        middle.extend(z[i:i+2] for i in range(0, len(z), 2))
    return [ends[0]]+middle+[ends[1]]


def layout(r):
    groups = route(r)
    wires = [(r+2*i, r+2*i+1) for i in range(len(groups)-1)]
    assert len(wires) >= r-1
    assert sorted(p for group in groups for p in group) == list(combinations(range(r), 2))
    base = Counter()
    for i, group in enumerate(groups):
        k = len(group)+(i > 0)+(i < len(groups)-1)
        assert k in (3, 4)
        assert len(set(v for p in group for v in p)) == 2*len(group)
        for p in group:
            for v in p:
                base[v] += 2**(k-2)
    renumber = {v: i for i, v in enumerate(sorted(range(r), key=lambda v: (base[v], v)))}
    groups = [[tuple(sorted((renumber[a], renumber[b]))) for a, b in z] for z in groups]
    gates = [([wires[i-1]] if i else [])+z+wires[i:i+1] for i, z in enumerate(groups)]
    decoration = [(v, w) for v in range(r) for wire in wires[:v] for w in wire]
    return wires, gates, decoration


def build(r, pattern):
    wires, gates, decoration = layout(r)
    assert len(pattern) == len(gates) and set(pattern) <= {0, 1}
    edges = list(decoration)
    centers = []
    n = r+2*len(wires)
    for ports, bit in zip(gates, pattern):
        assert len(set(x for p in ports for x in p)) == 2*len(ports)
        ids = []
        for bits in product((0, 1), repeat=len(ports)):
            if sum(bits) % 2 == bit:
                edges.extend((p[b], n) for p, b in zip(ports, bits))
                ids.append(n)
                n += 1
        centers.append(ids)
    m = comb(r, 2)
    assert n == r+(6*m-14 if r < 6 else 5*m-12+m % 2)
    assert all(0 <= u < v < n for u, v in edges) and len(set(edges)) == len(edges)
    seen = {0}
    while True:
        new = seen | {y for u, v in edges for x, y in ((u, v), (v, u)) if x in seen}
        if len(new) == len(seen):
            break
        seen = new
    assert len(seen) == n
    degrees = Counter(x for edge in edges for x in edge)
    assert all(degrees[i] < degrees[i+1] for i in range(r-1))
    assert all(degrees[u] == degrees[v] for u, v in wires)
    return dict(n=n, edges=sorted(edges), wires=wires, centers=centers, gates=gates,
                terminal_degrees=[degrees[i] for i in range(r)],
                wire_degrees=[degrees[u] for u, v in wires])


def pair(r):
    L = len(route(r))
    even, odd = [build(r, [b]+[0]*(L-1)) for b in (0, 1)]
    assert even['terminal_degrees'] == odd['terminal_degrees']
    return {'r': r, 'even': even, 'odd': odd}


def contract(graph, r, h, A, modulus=None):
    """Eliminate centers using actual edge lists, not a parity-gap formula."""
    n, wires = graph['n'], graph['wires']
    s = len(h)
    adj = [[] for _ in range(n)]
    for u, v in graph['edges']:
        adj[u].append(v)
        adj[v].append(u)
    indices = list(range(s))
    values = list(product(indices, repeat=2))
    color = [0]*n

    def reduce(x):
        return x % modulus if modulus else x

    @lru_cache(None)
    def star(neighbors):
        return reduce(sum(h[j]*prod(A[j][a] for a in neighbors) for j in indices))

    result = 0
    for z in product(indices, repeat=r):
        color[:r] = z
        vec = {(): prod(h[a] for a in z)}
        for i, centers in enumerate(graph['centers']):
            out = {}
            for nxt in (values if i < len(wires) else [()]):
                wt = 1
                for v, a in zip(wires[i] if nxt else (), nxt):
                    color[v] = a
                    wt *= h[a]*prod(A[a][z[b]] for b in adj[v] if b < r)
                total = 0
                for prev, value in vec.items():
                    for v, a in zip(wires[i-1] if prev else (), prev):
                        color[v] = a
                    total += value*prod(star(tuple(sorted(color[u] for u in adj[j]))) for j in centers)
                out[nxt] = reduce(wt*total)
            vec = out
        result = reduce(result+vec[()])
    return result


def coefficient(graph, r, d, u):
    """Closed leading coefficient of Z_even-Z_odd (not multiplied by 2^(L-1))."""
    result = Fraction(1, 2**(len(graph['gates'])-1))
    for gate in graph['gates']:
        k = len(gate)
        a = [x**k for x in d]
        s = sum(a)
        mu = Fraction(sum(x*y for x, y in zip(a, u)), s)
        def moment(j):
            return sum(x*(y-mu)**j for x, y in zip(a, u))/s
        kap = moment(k) - (3*moment(2)**2 if k == 4 else 0)
        result *= s**(2**(k-1))*kap
    for power in graph['wire_degrees']:
        result *= sum((d[i]*d[j])**power*(u[i]-u[j])**2 for i, j in product(range(r), repeat=2))
    def alternating(p):
        return prod(u[p[i]]-u[p[j]] for i, j in combinations(range(r), 2))
    result *= sum(alternating(p)*prod(d[i]**a for i, a in zip(p, graph['terminal_degrees']))
                  for p in permutations(range(r)))
    assert result.denominator == 1
    return int(result)


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('r', type=int)
    args = ap.parse_args()
    print(json.dumps(pair(args.r), separators=(',', ':')))
