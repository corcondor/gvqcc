"""Independent local verification: python3 proof_disk.py cases.txt paths.txt"""
import sys
from itertools import combinations, zip_longest
from collections import Counter


def check(case, path):
    m, p, d, *labels = map(int, case.split())
    assert 1 <= p <= 4 and 2 <= m <= p + 1 and d == 9 and len(labels) == 3*m
    assert all(0 <= x < d for x in labels)
    triples = [labels[i:i+3] for i in range(0, len(labels), 3)]
    allowed = {tuple(sorted(t)) for t in triples}

    def mate(x):
        return (x ^ 1) if x < 2*p else x

    first, *steps = map(int, path.split())
    assert 0 <= first < m
    ports = [(x, 0) for x in triples[first]]
    width, vertices = 3, 1
    edges = []
    for step in steps:
        k, rest = divmod(step, 1000)
        offset, rest = divmod(rest, 100)
        y, z = divmod(rest, 10)
        assert 0 <= offset < len(ports) and 0 <= k <= 3
        ports = ports[offset:] + ports[:offset]
        used = k or 2
        assert used <= len(ports)
        old, ports = ports[:used], ports[used:]
        if k == 0:
            (a, i), (b, j) = old
            assert i != j and mate(a) == b and y == z == 0
            edges.append((i, j))
        else:
            new = [y, z][:3-k]
            assert (k < 2 or z == 0) and (k < 3 or y == 0)
            triple = [mate(x) for x, _ in old] + new
            assert tuple(sorted(triple)) in allowed
            edges.extend((v, vertices) for _, v in old)
            ports.extend((x, vertices) for x in new)
            vertices += 1
        width = max(width, len(ports))
    assert not ports and width <= 6 and vertices % 2 == 0
    if vertices == 146:
        assert p == 4 and allowed == {(0, 4, 6), (2, 7, 7), (5, 5, 5),
                                     (3, 3, 7), (1, 1, 8)}
        # Additional check on the extremal graph, not used for the general bound.
        adj = [set() for _ in range(vertices)]
        for u, v in edges:
            assert u != v and u not in adj[v]
            adj[u].add(v)
            adj[v].add(u)
        assert all(len(ns) == 3 for ns in adj)
        for size in range(3):
            for deleted in combinations(range(vertices), size):
                marked = set(deleted)
                root = next(v for v in range(vertices) if v not in marked)
                queue = [root]
                marked.add(root)
                for v in queue:
                    for u in adj[v]:
                        if u not in marked:
                            marked.add(u)
                            queue.append(u)
                assert len(marked) == vertices
    return width, vertices


def main():
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    n = max_order = 0
    widths = Counter()
    detail = Counter()
    with open(sys.argv[1]) as cases, open(sys.argv[2]) as paths:
        for n, (case, path) in enumerate(zip_longest(cases, paths), 1):
            assert case and path, n
            width, order = check(case, path)
            widths[width] += 1
            m, p = map(int, case.split()[:2])
            detail[p, m, width] += 1
            max_order = max(max_order, order)
    assert n == 30536 and max_order == 146
    print('p m | length 3, 4, 5, 6')
    for p in range(1, 5):
        for m in range(2, p+2):
            print(p, m, '|', *(detail[p, m, w] for w in range(3, 7)))
    print(f'Checked {n} certificates, largest order {max_order}, widths {dict(widths)}')


if __name__ == '__main__':
    main()
