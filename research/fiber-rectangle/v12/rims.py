"""Finite checks for rims.tex, using only Python 3.10+ and the standard library.

The all-n proof is in the paper. Here we enumerate actual incidence labels,
not just hub sets, and traverse the face permutation of the specified rotation.
"""
from collections import defaultdict
from itertools import permutations


def rotation(n):
    """Row X at column i is n*X+i, with X=0,1,2 for A,B,C and X=3 for h."""
    assert n >= 4
    rot = {}
    for i in range(n):
        for row in range(3):
            j = n * row
            cycle = (j + (i - 1) % n, j + (i + 1) % n, 3 * n + i)
            rot[j + i] = cycle if row < 2 else cycle[::-1]
        cycle = (i, i + n, i + 2 * n)
        rot[3 * n + i] = cycle if i % 2 == 0 else cycle[::-1]
    for v, neighbors in rot.items():
        assert len(set(neighbors)) == 3 and v not in neighbors
        assert all(v in rot[u] for u in neighbors)
    return rot


def faces(rot):
    """Return the face walks, with one occurrence per directed edge."""
    todo = {(u, v) for u in rot for v in rot[u]}
    while todo:
        start = min(todo)
        u, v = start
        walk = []
        while True:
            todo.remove((u, v))
            walk.append(u)
            u, v = v, rot[v][(rot[v].index(u) + 1) % 3]
            if (u, v) == start:
                break
        yield walk


def disk_cycles(n, rot):
    """Trace the spanning tree's boundary and glue the two legs of each cut."""
    cuts = {(0, n - 1): 'a'}
    for i in range(n):
        for row, name in ((1, 'b'), (2, 'c')):
            ends = row * n + i, row * n + (i + 1) % n
            cuts[tuple(sorted(ends))] = name + str(i)
    # A state (v,u) stands at vertex v, about to examine the edge toward u.
    # On a cut we record the leg and turn in place instead of crossing it.
    v, u = 0, n - 1
    word = []
    for _ in range(12 * n):
        key = tuple(sorted((v, u)))
        if key in cuts:
            word.append(cuts[key])
        else:
            v, u = u, v
        u = rot[v][(rot[v].index(u) + 1) % 3]
    assert (v, u) == (0, n - 1)
    expected = ['a', 'a']
    for i in reversed(range(n)):
        j = (i - 1) % n
        b = [f'b{j}', f'b{i}']
        c = [f'c{i}', f'c{j}']
        expected.extend(c + b if i % 2 else b + c)
    assert word == expected
    positions = defaultdict(list)
    for k, token in enumerate(word):
        positions[token].append(k)
    successor = {}
    for p, q in positions.values():
        successor[p], successor[q] = (q + 1) % len(word), (p + 1) % len(word)
    lengths = []
    while successor:
        start = k = next(iter(successor))
        length = 0
        while k in successor:
            k = successor.pop(k)
            length += 1
        assert k == start
        lengths.append(length)
    return sorted(lengths)


def response(n, rot):
    """Count admissible triples by depth-first search along a frontier.

    Each label is an integer. Even labels are unbarred, and XOR 1 swaps
    members of a dual pair. Each hub triple has coefficient one, not 3!.
    """
    patterns = set()
    for i in range(n):
        patterns.update(permutations((2 * ((i - 1) % n) + 1, 2 * i, 2 * (n + i))))
        patterns.add((2 * (n + i) + 1,) * 3)
    index = defaultdict(set)
    for t in patterns:
        for slot, label in enumerate(t):
            index[slot, label].add(t)
    chosen = {}

    def count():
        if len(chosen) == len(rot):
            return 1
        # Extend a frontier vertex with the fewest remaining local options.
        frontier = {v for u in chosen for v in rot[u] if v not in chosen}
        best = None
        for v in frontier or {0}:
            options = patterns
            for slot, u in enumerate(rot[v]):
                if u in chosen:
                    dual = chosen[u][rot[u].index(v)] ^ 1
                    options = options & index[slot, dual]
            if not options:
                return 0
            if best is None or len(options) < len(best):
                node, best = v, options
        total = 0
        for t in best:
            chosen[node] = t
            total += count()
            del chosen[node]
        return total

    return count()


def main():
    print('n  vertices  edges  faces  genus  response  face lengths')
    for n in range(4, 13):
        rot = rotation(n)
        lengths = sorted(len(face) for face in faces(rot))
        vertices = len(rot)
        edges = sum(map(len, rot.values())) // 2
        chi = vertices - edges + len(lengths)
        value = response(n, rot)
        disk = disk_cycles(n, rot)
        assert len(disk) == len(lengths) and sum(disk) == 4 * n + 2
        if n == 5:
            assert disk == [1, 1, 1, 2, 2, 5, 5, 5]
        if n == 6:
            assert disk == [1, 1, 1, 2, 2, 2, 2, 3, 6, 6]
        assert sum(lengths) == 2 * edges
        assert lengths == sorted([n] * 3 + [6] * (2 * (n // 2)) + [3 * n + 6 * (n % 2)])
        assert chi == 2 - 2 * ((n - 1) // 2)
        assert value == 2 * n
        print(n, vertices, edges, len(lengths), 1 - chi // 2, value, lengths)


if __name__ == '__main__':
    main()
