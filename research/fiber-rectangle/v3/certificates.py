"""Exact certificates for the two negative-cycle-vector statements. Standard library.

All graphs are undirected and simple.  PAIRS lists just the negative edges of K_n.
The combinatorial proofs are in SIGNED_GRAPHS.md. No graph databases needed.
"""
from collections import Counter
from itertools import combinations, product
from math import factorial, comb


def require(test, *info):
    if not test:
        raise AssertionError(info)


def edge(i, j):
    return (min(i, j), max(i, j))


def edges(text):
    return [edge(*map(int, s.split('-'))) for s in text.split()]


PAIRS = {
    8: (edges('0-4 1-4 0-5 2-5 1-6 2-6 3-6'),
        edges('0-4 1-4 0-5 2-5 1-6 2-6 4-6')),
    9: (edges('0-4 1-5 2-5 0-6 3-6 5-6 0-7 1-7 2-7 4-7'),
        edges('0-4 1-5 2-5 0-6 4-6 5-6 0-7 1-7 2-7 4-7')),
    10: (edges('0-5 1-6 0-7 2-7 1-8 2-8 5-8 6-8'),
         edges('0-5 1-6 2-7 3-7 4-7 0-8 1-8 2-8 3-8 4-8 5-8')),
    11: (edges('0-6 1-6 0-7 2-7 3-7 1-8 2-8 4-8 5-8 6-8'),
         edges('0-6 1-6 2-7 3-7 4-7 0-8 2-8 5-8 6-8 7-8')),
    12: (edges('0-8 0-1 1-2 1-5 2-3 2-4 5-6 5-7 8-9 8-11 9-10'),
         edges('0-6 0-10 0-1 1-2 1-5 2-3 2-4 6-7 7-8 7-9 10-11')),
}


def triangle_degrees(n, neg):
    degree = [0]*n
    for i, j, k in combinations(range(n), 3):
        if sum(e in neg for e in [(i, j), (j, k), (i, k)]) % 2:
            for v in (i, j, k):
                degree[v] += 1
    return sorted(degree)


def subset_profile(n, neg):
    """Classify edge subsets as path unions, single cycles, or irrelevant."""
    paths, cycles = Counter(), Counter()
    for k in range(1, len(neg)+1):
        for subset in combinations(neg, k):
            adj = {}
            for a, b in subset:
                adj.setdefault(a, []).append(b)
                adj.setdefault(b, []).append(a)
            if max(map(len, adj.values())) > 2:
                continue
            todo = set(adj)
            components = 0
            while todo:
                components += 1
                stack = [todo.pop()]
                while stack:
                    for v in adj[stack.pop()]:
                        if v in todo:
                            todo.remove(v)
                            stack.append(v)
            if len(adj) == k+components:
                paths[k, components] += 1
            elif len(adj) == k and components == 1:
                cycles[k] += 1
    return paths, cycles


def expansion(n, paths, cycles):
    out = []
    for length in range(3, n+1):
        neg = (-2)**(length-1)*cycles[length]
        for (k, p), count in paths.items():
            if length >= k+p:
                neg += ((-2)**(k-1)*count*comb(n-k-p, length-k-p)
                        * 2**(p-1)*factorial(length-k-1))
        out.append(neg)
    return out


def path_dp(n, neg):
    """Direct signed traversal. States: used vertices, last vertex, path parity."""
    ans = [0]*(n+1)
    neg = set(neg)
    for start in range(n-2):
        states = {(1 << start, start, 0): 1}
        for length in range(2, n-start+1):
            nxt = Counter()
            for (used, end, parity), mult in states.items():
                for v in range(start+1, n):
                    if (used >> v) & 1:
                        continue
                    new = parity ^ (edge(end, v) in neg)
                    nxt[used | (1 << v), v, new] += mult
                    if length >= 3 and new ^ ((start, v) in neg):
                        ans[length] += mult
            states = nxt
    require(not any(z % 2 for z in ans))
    return [z//2 for z in ans[3:]]


def tree_marker(neg):
    adj = [set() for _ in range(12)]
    for i, j in neg:
        adj[i].add(j)
        adj[j].add(i)
    reached = {0}
    for _ in range(11):
        reached |= set().union(*(adj[i] for i in reached))
    require(len(reached) == 12 and len(neg) == 11 and max(map(len, adj)) == 3)
    w, = [i for i in range(12) if len(adj[i]) == 2 and min(len(adj[j]) for j in adj[i]) == 1]
    u, = [j for j in adj[w] if len(adj[j]) == 3]
    return sum(len(adj[i]) == 3 for i in adj[u])


def verify_pairs():
    report = {}
    for n, pair in PAIRS.items():
        profiles = []
        vectors = []
        record = {}
        for neg in pair:
            require(len(set(neg)) == len(neg) and all(0 <= i < j < n for i, j in neg))
            profiles.append(subset_profile(n, neg))
            direct = path_dp(n, neg)
            require(direct == expansion(n, *profiles[-1]), n, neg)
            vectors.append(direct)
        require(vectors[0] == vectors[1], n)
        record['common_vector'] = vectors[0]
        if n < 12:
            a, b = [triangle_degrees(n, neg) for neg in pair]
            require(a != b)
            record['triangle_degrees'] = [a, b]
        else:
            markers = list(map(tree_marker, pair))
            require(markers == [0, 1])
            require(profiles[0] == profiles[1] and not profiles[0][1])
            record['tree_markers'] = markers
            paths = profiles[0][0]
            record['profile_rows_p_from_1'] = {
                k: [paths[k, p] for p in range(1, 7)] for k in range(1, 12)}
            require(all(s*(12-s) > 2*min(3*s, 11) for s in range(1, 7)))
        report[n] = record
    return report


def all_cycles(n):
    """All undirected simple cycles of K_n as edge masks."""
    from itertools import permutations
    bits = {e: 1 << j for j, e in enumerate(combinations(range(n), 2))}
    for length in range(3, n+1):
        for subset in combinations(range(n), length):
            for tail in permutations(subset[1:]):
                if tail[0] < tail[-1]:
                    order = (subset[0],)+tail
                    yield length, sum(bits[edge(x, y)] for x, y in zip(order, order[1:]+order[:1]))


def dimension_check(n=5):
    """All underlying graphs, all signatures. Check the centered Gram matrix."""
    loops = list(all_cycles(n))
    strata = Counter()
    trials = 0
    for graph in range(1 << comb(n, 2)):
        family = [(k, mask) for k, mask in loops if mask & graph == mask]
        counts = Counter(k for k, _ in family)
        strata[len(counts)] += 1
        gram = Counter()
        sign = graph
        while True:
            trials += 1
            vals = {k: 0 for k in counts}
            for k, mask in family:
                vals[k] += (-1)**((mask & sign).bit_count())
            for i, j in product(counts, repeat=2):
                gram[i, j] += vals[i]*vals[j]
            if not sign:
                break
            sign = (sign-1) & graph
        for i, j in product(counts, repeat=2):
            require(gram[i, j] == (counts[i] << graph.bit_count() if i == j else 0))
    return {'vertices': n, 'graphs_by_dimension': dict(strata), 'signings_total': trials}
