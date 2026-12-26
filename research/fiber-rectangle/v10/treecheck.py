"""Unrooted centroid extraction from the full three-color polynomial.
Only the edge and class counts in each monomial are used by extract().
"""
from collections import Counter
from itertools import product


def profile(n, edges, q):
    """Monomial = class sizes, then upper triangle in row-major order."""
    pairs = [(i, j) for i in range(q) for j in range(i, q)]
    idx = [[q+pairs.index(tuple(sorted((i, j)))) for j in range(q)] for i in range(q)]
    hist = Counter()
    for z in product(range(q), repeat=n):
        tag = [0]*(q+len(pairs))
        for i in z:
            tag[i] += 1
        for u, v in edges:
            tag[idx[z[u]][z[v]]] += 1
        hist[tuple(tag)] += 1
    return hist


def extract(hist):
    core, halves = Counter(), Counter()
    for (a, b, c, aa, ab, ac, bb, bc, cc), count in hist.items():
        n = a+b+c
        if not a or aa != a-1:
            continue
        if not c:
            core[a, ab] += count
        if 2*c >= n and ac == 1 and not bc:
            core[a, ab+1] -= count
            if 2*c == n:
                halves[a, ab] += count
    assert all(v >= 0 for v in core.values())
    return tuple(sorted((+core).items())), tuple(sorted(halves.items()))


def adjacency(n, edges):
    a = [set() for _ in range(n)]
    for i, j in edges:
        a[i].add(j)
        a[j].add(i)
    return a


def canonical(n, edges):
    a = adjacency(n, edges)
    def signature(i, parent):
        return tuple(sorted(signature(j, i) for j in a[i] if j != parent))
    return min(signature(i, -1) for i in range(n))


def free_trees(limit):
    trees = {(): ()}
    for n in range(1, limit+1):
        yield n, list(trees.values())
        nxt = {}
        if n < limit:
            for g in trees.values():
                for u in range(n):
                    h = g+((u, n),)
                    nxt[canonical(n+1, h)] = h
            trees = nxt


def direct(n, edges):
    a = adjacency(n, edges)
    def size(i, parent):
        return 1+sum(size(j, i) for j in a[i] if j != parent)
    centroids = [i for i in range(n) if all(2*size(j, i) <= n for j in a[i])]
    assert len(centroids) in (1, 2)
    def mul(p, q):
        ans = Counter()
        for (x, y), c in p.items():
            for (u, v), d in q.items():
                ans[x+u, y+v] += c*d
        return ans
    def branch(i, parent):
        f = Counter({(1, 0): 1})
        for j in a[i]:
            if j != parent:
                b = branch(j, i)
                b[0, 1] += 1
                f = mul(f, b)
        return f
    if len(centroids) == 1:
        core, halves = branch(centroids[0], -1), Counter()
    else:
        i, j = centroids
        x, y = branch(i, j), branch(j, i)
        core, halves = mul(x, y), x+y
    return tuple(sorted(core.items())), tuple(sorted(halves.items()))


def caterpillar(leaves):
    edges = [(j, j+1) for j in range(len(leaves)-1)]
    v = len(leaves)
    for j, count in enumerate(leaves):
        for _ in range(count):
            edges.append((j, v))
            v += 1
    return edges


def check():
    cases = {}
    for n, trees in free_trees(11):
        observed, two, three = set(), set(), 0
        for edges in trees:
            a = direct(n, edges)
            assert a not in observed
            observed.add(a)
            two.add(tuple(sorted(profile(n, edges, 2).items())))
            if n <= 8:
                assert extract(profile(n, edges, 3)) == a
                three += 1
        cases[n] = [len(trees), len(two), len(observed), three]
    assert cases[11][:3] == [235, 234, 235]
    x, y = [caterpillar(v) for v in ((1, 1, 0, 2, 2), (1, 2, 1, 0, 2))]
    assert canonical(11, x) != canonical(11, y)
    assert profile(11, x, 2) == profile(11, y, 2)
    f, g = [profile(11, e, 3) for e in (x, y)]
    assert extract(f) == direct(11, x) != direct(11, y) == extract(g)
    tag = next(t for t in sorted(set(f) | set(g)) if f[t] != g[t])
    return {'n: trees, P2 classes, centroid keys, direct P3 extractions': cases,
            '11_vertex_witness': dict(tag=tag, coefficients=[f[tag], g[tag]],
                                     three_color_assignments=3**11)}


if __name__ == '__main__':
    print(check())
