"""Exact four-coloring by integrating nonzero differences on triangular faces.

Input: a JSON list of triples of integer vertex IDs. Checks the F_2 cycle
space condition directly, not planarity. Backtracking can be exponential.
Run `python3 four.py --example octahedron` or `python3 four.py faces.json`.
"""
from itertools import combinations, product
import json

EXAMPLES = {
    'tetrahedron': list(combinations(range(4), 3)),
    'octahedron': list(product((0, 1), (2, 3), (4, 5))),
    'bipyramid5': [(v, i, (i+1) % 5) for v in (5, 6) for i in range(5)],
    'icosahedron': [(10, i, (i+1) % 5) for i in range(5)]
        + [(11, i+5, (i+1) % 5+5) for i in range(5)]
        + [(i, (i+1) % 5, i+5) for i in range(5)]
        + [((i+1) % 5, i+5, (i+1) % 5+5) for i in range(5)]}


def face_system(faces):
    if not faces or any(len(t) != 3 or len(set(t)) != 3 or
                        not all(type(x) is int for x in t) for t in faces):
        raise ValueError('Need triples of distinct integer IDs')
    edges = sorted(set(e for t in faces for e in combinations(sorted(t), 2)))
    ids = {e: i for i, e in enumerate(edges)}
    triangles = [tuple(ids[e] for e in combinations(sorted(t), 2)) for t in faces]
    adj = {}
    for i, (a, b) in enumerate(edges):
        adj.setdefault(a, []).append((b, i))
        adj.setdefault(b, []).append((a, i))
    start = min(adj)
    reached, todo = {start}, [start]
    while todo:
        for v, _ in adj[todo.pop()]:
            if v not in reached:
                reached.add(v)
                todo.append(v)
    if len(reached) != len(adj):
        raise ValueError('Disconnected graph')
    pivots = {}
    for t in triangles:
        row = sum(1 << j for j in t)
        while row:
            j = row.bit_length()-1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    if len(pivots) != len(edges)-len(adj)+1:
        raise ValueError('The supplied triangles do not span the cycle space')
    return edges, triangles, adj


def assignments(n, triples):
    """One representative per global permutation of the three labels."""
    neighbors = [set() for _ in range(n)]
    for t in triples:
        for e in t:
            neighbors[e].update(set(t)-{e})
    a = [0]*n
    for i, e in enumerate(triples[0], 1):
        a[e] = i
    def visit():
        if all(a):
            yield tuple(a)
            return
        options, index = {1, 2, 3}, None
        for i, x in enumerate(a):
            if x:
                continue
            s = {1, 2, 3}-{a[j] for j in neighbors[i]}
            if not s:
                return
            if index is None or len(s) < len(options):
                index, options = i, s
        for v in sorted(options):
            a[index] = v
            yield from visit()
            a[index] = 0
    yield from visit()


def integrate(adj, labels):
    r = min(adj)
    c, todo = {r: 0}, [r]
    while todo:
        u = todo.pop()
        for v, e in adj[u]:
            x = c[u] ^ labels[e]
            if v not in c:
                c[v] = x
                todo.append(v)
            if c[v] != x or c[v] == c[u]:
                raise ArithmeticError('Inconsistent differences')
    return dict(sorted(c.items()))


def solve(faces, count=False):
    edges, triples, adj = face_system(faces)
    first, n = None, 0
    for labels in assignments(len(edges), triples):
        c = integrate(adj, labels)
        if first is None:
            first = c
        n += 1
        if not count:
            break
    answer = dict(vertices=len(adj), edges=len(edges), triangles=len(triples), coloring=first)
    if count:
        answer.update(nonzero_flows=6*n, proper_vertex_colorings=24*n)
    return answer


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('faces', nargs='?')
    parser.add_argument('--example', choices=sorted(EXAMPLES))
    parser.add_argument('--count', action='store_true')
    args = parser.parse_args()
    if bool(args.faces) == bool(args.example):
        parser.error('Provide a faces file or --example NAME')
    if args.faces:
        with open(args.faces) as f:
            faces = json.load(f)
    else:
        faces = EXAMPLES[args.example]
    print(json.dumps(solve(faces, args.count), indent=2))
