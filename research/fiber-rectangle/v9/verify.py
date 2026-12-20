"""Cross-check rotor sums, edge lists, nested message contractions and proof ingredients."""
import json
from random import Random
import nested
import rotors
import numpy as np


def minfill(edges):
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    def cost(v):
        s = adj[v]
        return sum(len(s-adj[u])-1 for u in s), len(s), v
    order = []
    while adj:
        v = min(adj, key=cost)
        s = adj.pop(v)
        order.append((v, len(s)))
        for u in s:
            adj[u].remove(v)
            adj[u].update(s-{u})
    return order


def eliminate(edges, matrix, modulus=None):
    """Generic vertex elimination on ordinary graphs, independent of any gadget cut."""
    order = minfill(edges)
    s = len(matrix)
    w = max(d for _, d in order)
    assert s**w <= 8_000_000
    m = np.array(matrix, dtype=np.int64 if modulus else object)
    idx = {v: i for i, (v, _) in enumerate(order)}
    buckets = [[] for _ in order]
    for x, y in edges:
        i, j = sorted((idx[x], idx[y]))
        buckets[i].append(((i, j), m))
    for i, bucket in enumerate(buckets):
        scope = sorted(set().union(*(xs for xs, _ in bucket)))
        assert scope[0] == i and len(scope) == order[i][1]+1
        out = 0
        for a in range(s):
            z = 1
            for xs, T in bucket:
                shape = tuple(s if v in xs else 1 for v in scope[1:])
                z = z*np.asarray(T[a]).reshape(shape)
                if modulus:
                    z = z % modulus
            out = out+z
        bucket.clear()
        if modulus:
            out = out % modulus
        if len(scope) > 1:
            buckets[scope[1]].append((scope[1:], out))
    return int(out), w


def block_tests():
    """Check the Cayley word estimate at small depths without building the group."""
    result = {}
    words = [((1, 0, 0, 1), None)]
    for g in range(1, 12):
        words = [((a*x+c, b*x+d, (1-x*x)*a-x*c, (1-x*x)*b-x*d), x)
                 for (a, b, c, d), last in words for x in (-2, 0, 2) if last != x]
        modulus = 5**g+2
        assert len(words) == 3*2**(g-1)
        assert all(tuple(z % modulus for z in mat) != (1, 0, 0, 1) for mat, _ in words)
        result[g] = len(words)
    return sum(result.values())


def run():
    cases = []
    for row in rotors.pairs():
        for name in ('direct', 'cross'):
            data = row[name]
            value, width = eliminate(data['edges'], row['matrix'])
            assert value == data['value']
        cases.append(dict(n=row['n'], direct=row['direct']['value'], cross=row['cross']['value']))
    rows = []
    for q, compact in [(2, False), (2, True), (3, True), (4, True), (5, True)]:
        graphs = [nested.graph(q, bit, compact) for bit in (False, True)]
        n = graphs[0][0]
        assert n == graphs[1][0]
        lo = nested.contract(q, nested.target(q), compact)
        hi = nested.contract(q, nested.target(q+1), compact)
        assert lo[0] == lo[1] and hi[0] != hi[1]
        potts = nested.contract(q, [[2+7*(i == j) for i in range(3)] for j in range(3)], compact)
        assert potts[0] == potts[1]
        record = dict(q=q, vertices=n, edges=len(graphs[0][1]), factors=4 if compact else 8,
                      lower=lo, next=hi, potts3=potts)
        if q <= 3:
            for i, (_, edges) in enumerate(graphs):
                # Fixed vertex permutations affect elimination cost only.
                perm = list(range(n))
                Random(0 if compact else 4).shuffle(perm)
                relabeled = [(perm[u], perm[v]) for u, v in edges]
                value, width = eliminate(relabeled, nested.target(q+1), nested.MOD)
                assert value == hi[i]
            record['edge_list_rechecked'] = True
        rows.append(record)
    return dict(rotors=cases, nested_modulus=nested.MOD, matrix=nested.TARGET, nested=rows,
                reduced_nonidentity_words_through_length_11=block_tests())


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Do not disable assertions')
    print(json.dumps(run(), indent=2))
