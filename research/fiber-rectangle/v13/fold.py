"""Finite checks for fold.tex. Run with Python 3, without -O or dependencies.

The W6 rotations and incidence-search method follow Part XII, v12/rims.py.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations


# A positive state i+1 denotes a_i, 7+i denotes b_i. Negation takes mates.
def patterns(fold):
    local = Counter()
    a = [1, 2, 3, -1 if fold else 4, 5, 6]
    for i in range(6):
        local.update(permutations((-a[i-1], a[i], 7+i)))
        local[(-7-i,) * 3] += 1
    return local


def transition(local):
    adj = defaultdict(set)
    for x, y, _ in local:
        adj[-x].add(y)
    assert set(adj) == set().union(*adj.values())
    return adj


def returns(adj):
    result = []
    for x in adj:
        states = {x}
        for k in range(1, 7):
            states = {z for y in states for z in adj[y]}
            if x in states:
                result.append(k)
                break
        else:
            result.append(None)
    return Counter(result)


def identify(adj, x, y):
    # Collapse two letters and simultaneously their mates (possibly one pair).
    q = {i: i for i in adj}
    q[x], q[-x] = (y, -y) if x != -y else (y, y)
    out = defaultdict(set)
    for i in adj:
        out[q[i]].update(q[j] for j in adj[i])
    return out


def admissible(adj):
    return not any(k is not None and k < 6 for k in returns(adj))


def extensions(local, adj):
    # Try every marked rim arrow on Q's state set, retaining its hub terms.
    rim = sorted(x for x in adj if abs(x) <= 6)
    for x in rim:
        for y in rim:
            for b in range(7, 13):
                t = (-x, y, b)
                if t not in local and admissible(transition(set(local) | set(permutations(t)))):
                    yield t


def legal(adj):
    return [(x, y) for x, y in combinations(sorted(adj), 2)
            if admissible(identify(adj, x, y))]


def rotation():
    rot = {}
    for i in range(6):
        for r in range(3):
            v = 6*r
            c = (v+(i-1)%6, v+(i+1)%6, 18+i)
            rot[v+i] = c if r < 2 else c[::-1]
        c = (i, 6+i, 12+i)
        rot[18+i] = c if i%2 == 0 else c[::-1]
    return rot


def face_lengths(rot):
    darts = {(v, w) for v in rot for w in rot[v]}
    lengths = []
    while darts:
        u, v = start = min(darts)
        length = 0
        while True:
            darts.remove((u, v))
            length += 1
            u, v = v, rot[v][(rot[v].index(u)+1)%3]
            if (u, v) == start:
                break
        lengths.append(length)
    return sorted(lengths)


def contraction(rot, local):
    """Branch on incidence triples, without assuming where the hubs occur."""
    match = defaultdict(set)
    for t in local:
        for i, x in enumerate(t):
            match[i, x].add(t)
    chosen = {}

    def extend():
        if len(chosen) == len(rot):
            return 1
        frontier = {u for v in chosen for u in rot[v] if u not in chosen}
        best = None
        for v in frontier or {0}:
            options = local.keys()
            for i, u in enumerate(rot[v]):
                if u in chosen:
                    options = options & match[i, -chosen[u][rot[u].index(v)]]
            if not options:
                return 0
            if best is None or len(options) < len(best):
                node, best = v, options
        value = 0
        for t in best:
            chosen[node] = t
            value += local[t] * extend()
            del chosen[node]
        return value

    return extend()


def main():
    rot = rotation()
    lengths = face_lengths(rot)
    assert lengths == [6]*9 + [18]
    print('W6 face lengths:', lengths)
    for folded in (False, True):
        local = patterns(folded)
        adj = transition(local)
        dist = returns(adj)
        pairs = legal(adj)
        value = contraction(rot, local)
        print('states:', len(adj), 'first returns:', dist, 'Z:', value)
        print('allowed unordered letter identifications:', pairs)
        assert len(adj) == (22 if folded else 24)
        assert dist == {6: len(adj)}
        if folded:
            assert not list(extensions(local, adj))
            print("No new admissible marked rim arrow out of 600 candidates.")
        assert pairs == ([] if folded else [(-i, (i-1+3)%6+1) for i in range(6, 0, -1)])
        assert value == (24 if folded else 12)


if __name__ == '__main__':
    main()
