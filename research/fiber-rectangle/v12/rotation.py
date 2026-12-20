"""Reconstruct a multigraph with a rotation system, independently checking planarity.
Usage: python3 rotation.py cases.txt paths.txt
"""
from collections import Counter
from itertools import zip_longest
import sys


def verify(case, path):
    m, p, d, *a = map(int, case.split())
    assert d == 9 and 1 <= p <= 4 and 2 <= m <= p+1 and len(a) == 3*m
    assert all(0 <= x < d for x in a)
    support = {tuple(sorted(a[i:i+3])) for i in range(0, len(a), 3)}
    first, *moves = map(int, path.split())
    assert 0 <= first < m

    def mate(c):
        return c ^ 1 if c < 2*p else c

    # Darts 3*i,3*i+1,3*i+2 give the rotation of vertex i.
    labels = a[3*first:3*first+3]
    live = [0, 1, 2]
    edge = {}

    def pair(x, y):
        assert x not in edge and y not in edge and x//3 != y//3
        assert mate(labels[x]) == labels[y]
        edge[x], edge[y] = y, x

    for move in moves:
        k, args = divmod(move, 1000)
        start, rem = divmod(args, 100)
        assert 0 <= k <= 3 and 0 <= start < len(live)
        live = live[start:] + live[:start]
        if k == 0:
            pair(live[0], live[1])
            del live[:2]
        else:
            assert k <= len(live)
            # Supply the reverse rotation at an attached vertex along the seam.
            v = len(labels)
            labels.extend(mate(labels[x]) for x in reversed(live[:k]))
            labels.extend(divmod(rem, 10)[:3-k])
            for j in range(k):
                pair(live[j], v+k-1-j)
            live = live[k:] + list(range(v+k, v+3))
    assert not live and len(edge) == len(labels)
    for i in range(0,len(labels),3):
        assert tuple(sorted(labels[i:i+3])) in support
    # The graph is connected: every new vertex attaches to an existing one.
    # Count face walks, crossing a paired dart then rotating to its successor.
    unseen = set(edge)
    faces = 0
    while unseen:
        start = t = next(iter(unseen))
        faces += 1
        while t in unseen:
            unseen.remove(t)
            i, j = divmod(edge[t], 3)
            t = 3*i + (j+1)%3
        assert t == start
    assert len(labels)//3 - len(edge)//2 + faces == 2
    return len(labels)//3


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require assertions')
    with open(sys.argv[1]) as inp, open(sys.argv[2]) as paths:
        orders = Counter(verify(case, path) for case, path in zip_longest(inp, paths))
    assert sum(orders.values()) == 30536
    print('Spherical rotation systems:', sum(orders.values()), 'max vertices:', max(orders))
