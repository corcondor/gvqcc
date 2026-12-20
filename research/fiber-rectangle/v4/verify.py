"""Independent small checks for the review drafts, using integers only.

No network, numerical packages or Lean installation needed. Run from v4.
The sibling v3 directory is used only to cross-check the original lists.
"""
import itertools as it
import json
import math
from collections import Counter
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'v3'))
import certificates as old


def ensure(condition, *data):
    if not condition:
        raise AssertionError(data)


def tree_polynomial(edges):
    adj = [set() for _ in range(12)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)

    def visit(u, parent):
        # Exponents are (selected edges, degree-one vertices, selected children).
        q = Counter({(0, 0, 0): 1})
        for v in sorted(adj[u] - {parent}):
            children = visit(v, u)
            result = Counter()
            for (k, b, z), m in q.items():
                for selected, pol in enumerate(children):
                    if z + selected > 2:
                        continue
                    for (i, j), c in pol.items():
                        result[k+i+selected, b+j, z+selected] += m*c
            q = result
        out = [Counter(), Counter()]
        for (k, b, z), m in q.items():
            for selected in range(2):
                if z + selected <= 2:
                    out[selected][k, b + (z+selected == 1)] += m
        return out
    return visit(0, -1)[0]


def paper_certificates():
    tex = (HERE/'paper/vectors.tex').read_text()
    lean = (HERE/'lean/NCV/Certificates.lean').read_text()
    cases = {}
    for n, pair in old.PAIRS.items():
        for label, graph in zip('AB', pair):
            name = 'tree'+label if n == 12 else label.lower()+str(n)
            line = next(s for s in lean.splitlines() if s.startswith('def '+name+' : Graph'))
            code_edges = [tuple(map(int, e)) for e in re.findall(r'\((\d+),\s*(\d+)\)', line)]
            ensure(code_edges == graph, name)
    for size, row, t, multiplicity in re.findall(r'^(\d+) *& \\texttt\{([\d ]+)\}&(\d+)&(\d+)', tex, re.M):
        n = int(size)
        edges = [tuple(map(int, e)) for e in row.split()]
        entries = cases.setdefault(n, [])
        ensure(edges == old.PAIRS[n][len(entries)], n)
        ensure(old.triangle_degrees(n, edges).count(int(t)) == int(multiplicity))
        direct = old.path_dp(n, edges)
        ensure(','.join(map(str, direct)) in tex)
        ensure(direct == old.expansion(n, *old.subset_profile(n, edges)))
        entries.append(direct)
    ensure(list(cases) == [8, 9, 10, 11] and all(len(w) == 2 and w[0] == w[1] for w in cases.values()))
    polys = []
    for g, block in zip(old.PAIRS[12], re.findall(r'\\foreach \\i/\\j in \{([\d/,]+)\}', tex)):
        actual = [tuple(map(int, e.split('/'))) for e in block.split(',')]
        ensure(g == actual)
        C = tree_polynomial(g)
        paths, cycles = old.subset_profile(12, g)
        ensure(not cycles)
        ensure(C == {(0, 0): 1, **{(k, 2*p): count for (k,p),count in paths.items()}})
        for k in range(1, 9):
            row = '&'.join(str(v) for v in [k]+[C[k,2*p] for p in range(1,7)])
            ensure(row+'\\\\' in tex)
        polys.append(C)
    ensure(len(polys) == 2 and polys[0] == polys[1])
    return {'finite_pairs': list(cases), 'tree_subsets_including_empty': sum(polys[0].values())}


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            key = x.bit_length()
            if key not in pivots:
                pivots[key] = x
                break
            x ^= pivots[key]
    return len(pivots)


def five_vertices():
    graph = {'01','02','04','13','14','23','34'}
    neg = {'14','23'}
    cycles = {}
    for length in range(3,6):
        for order in it.permutations('01234', length):
            if order[0] != min(order) or order[1] >= order[-1]:
                continue
            walk = ''.join(order)+order[0]
            edges = {''.join(sorted((i,j))) for i,j in zip(walk, walk[1:])}
            if edges <= graph:
                cycles[walk] = (-1)**len(edges & neg)
    tours = {s: sign for s,sign in cycles.items() if len(s)==6}
    ensure(len(tours)==2 and all(v == 1 for v in tours.values()))
    bad = [s for s,v in cycles.items() if v == -1]
    ensure(not set.intersection(*(set(s) for s in bad)) and any(len(s)==5 for s in bad))
    return {'tours': tours, 'negative_cycles': sorted(bad)}


def hamilton(sizes):
    q = len(sizes)
    boxes, start = [], q
    for m in sizes:
        boxes.append(range(start, start+m))
        start += m
    edges = list(it.product(range(q), range(q, start)))
    for box in boxes:
        edges += list(it.combinations(box, 2))
    adj = [[] for _ in range(start)]
    for i, (a, b) in enumerate(edges):
        adj[a].append((b, 1 << i))
        adj[b].append((a, 1 << i))
    tours = []
    def dfs(last, seen, mask, first):
        for v, bit in adj[last]:
            if v == 0 and seen == (1 << start)-1 and first < last:
                tours.append(mask | bit)
            elif not (seen >> v) & 1:
                dfs(v, seen | (1 << v), mask | bit, first if last else v)
    dfs(0, 1, 0, None)
    ensure(len(tours) == math.factorial(q-1)*math.factorial(q)*math.prod(map(math.factorial, sizes))//2)
    ensure(len(set(tours)) == len(tours))
    for i in range(len(edges)):
        ensure(0 < sum((mask >> i) & 1 for mask in tours) < len(tours))
    signatures = Counter()
    for signs in it.product((0, 1), repeat=q):
        neg = sum(1 << i for i, (u, v) in enumerate(edges)
                  if any(s and u in box and v in box for s, box in zip(signs, boxes)))
        actual = {(neg & tour).bit_count() % 2 for tour in tours}
        expected = sum(s*(m-1) for s, m in zip(signs, sizes)) % 2
        ensure(actual == {expected})
        signatures['negative' if expected else 'positive'] += 1
    z = len(edges)-start+1
    w = rank(c ^ tours[0] for c in tours)
    ensure(z-w == q and rank(tours) == w+int(any(m % 2 == 0 for m in sizes)))
    return {'boxes': sizes, 'vertices': start, 'edges': len(edges), 'cycles': len(tours),
            'cycle_dimension': z, 'difference_dimension': w, 'tour_rank': rank(tours),
            'constant_classes': signatures}


def point(parts):
    n = sum(parts)
    x = sum(a*b for a,b in it.combinations(parts,2))
    y = sum(a*b*c for a,b,c in it.combinations(parts,3))
    return 2*x, 2*(n-2)*x-4*y


def hull(points):
    def half(seq):
        out = []
        for x,y in seq:
            while len(out) >= 2:
                (a,b), (c,d) = out[-2:]
                if (c-a)*(y-b) > (d-b)*(x-a):
                    break
                out.pop()
            out.append((x,y))
        return out[:-1]
    pts = sorted(set(points))
    return sorted(half(pts)+half(reversed(pts)))


def k3_check():
    # Independent count: each triple has six complements of perfect matchings.
    def count(x):
        neg = 0
        for p in it.permutations(range(3)):
            parity = sum((x[j] >> i) & 1 for i,j in it.product(range(2),range(3)) if p[i] != j)
            neg += parity % 2
        return neg
    triples = {s: count(s) for s in it.product(range(4), repeat=3)}
    tested = 0
    for n in range(3, 8):
        for x in it.product(range(4), repeat=n):
            four = sum((a^b).bit_count()*(3-(a^b).bit_count()) for a,b in it.combinations(x,2))
            six = sum(triples[p] for p in it.combinations(x,3))
            ensure((four,six) == point([x.count(i) for i in range(4)]), x)
            tested += 1
    total, show = 0, {}
    for n in range(3, 61):
        pts = set()
        for a in range(n+1):
            for b in range(n-a+1):
                for c in range(n-a-b+1):
                    pts.add(point((a,b,c,n-a-b-c)))
                    total += 1
        vertices = hull(pts)
        predicted = [point([n//s+(i<n%s) for i in range(s)]) for s in range(1,min(n,4)+1)
                     if not (n == 4 and s == 3)]
        ensure(vertices == sorted(predicted), n, vertices, predicted)
        if n in (3,4,5,6,12,60):
            show[n] = {'hull': vertices, 'distinct_vectors': len(pts)}
    return {'normalized_signings_3_to_7': tested, 'multiplicity_tuples_3_to_60': total, 'samples': show}


if __name__ == '__main__':
    print(json.dumps({'certificates': paper_certificates(), 'K3n': k3_check(), 'five_vertices': five_vertices(),
                      'hamilton': [hamilton([3,3,3]), hamilton([4,3,3])]}, indent=2))
