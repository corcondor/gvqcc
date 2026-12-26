"""R32. Exhaustive examples without competition data. Run python cuts32.py."""
from itertools import product

def space(*generators):
    S = {0}
    for x in generators:
        S |= {s ^ x for s in S}
    return frozenset(S)

def dim(S):
    assert len(S) & (len(S) - 1) == 0
    return len(S).bit_length() - 1

def check_cells(n):
    one = (1 << n) - 1
    spaces = {space(one)}
    for x in range(1, 1 << (n-1)):
        spaces |= {space(*S, x) for S in spaces if x not in S}
    cuts = partitions = 0
    for T in spaces:
        for a in T:
            if not 0 < a < (one ^ a):
                continue
            cuts += 1
            def sym(p):
                return [(m, p ^ m) for m in T if m & p == m and 0 < m < (p ^ m)]
            s, t = sym(a), sym(one ^ a)
            direct = set()
            for b in T:
                z = a & b
                if z not in T or z in space(one, a, b):
                    continue
                direct.add(tuple(sorted((z, a^z, b^z, one^a^b^z))))
            assert direct == {tuple(sorted(v+w)) for v in s for w in t}
            r, u = (dim({v for v in T if v & p == v}) for p in (a, one^a))
            assert len(direct) == ((1 << (r-1))-1) * ((1 << (u-1))-1)
            partitions += len(direct)
    print('six points, spaces, cuts, incident partitions', len(spaces), cuts, partitions)

def example():
    # Two groups of four entries, 00, 01, 10, 11 in each group.
    one = 255
    G = space(15, 240)
    x, y = 0xaa, 0xcc
    start = space(*G, x, y)
    def D(v):
        return min(v ^ t for t in G)
    W = {D(v) for v in range(256)}
    def supp(v):
        return {g for g in (15, 240) if v & g not in (0, g)}
    edges = {(u, v) for u in W for v in W if 0 < u < v and not supp(u) & supp(v)}
    C = space(D(x), D(y), 1, 2, 4)
    assert dim(C) == 5 and all(u in C or v in C for u, v in edges)
    for a, b in product(range(256), repeat=2):
        if dim(space(D(a), D(b))) < 2:
            assert D(a & b) in space(*C, D(a), D(b))
    print('projection dimension, edges, independent lower bound', len(W).bit_length()-1, len(edges), 6-dim(C))
    for cap in range(2, 7):
        todo = {start: 0}
        while todo and len(next(iter(todo))) < 256:
            nxt = {}
            for U, k in todo.items():
                R = {D(z) for z in U}
                for a, b in product(R, repeat=2):
                    A = sum(dim(space(g, a & g, b & g)) for g in (15, 240))
                    if A > cap:
                        continue
                    cost = int(dim(space(a, b)) == 2)
                    for s, t in product(G, repeat=2):
                        z = (a ^ s) & (b ^ t)
                        if z not in U:
                            V = U | frozenset(q ^ z for q in U)
                            nxt[V] = min(nxt.get(V, 100), k+cost)
            todo = nxt
        best = min(todo.values(), default=None)
        assert best == {4: 2, 5: 2, 6: 1}.get(cap)
        print('peak cap', cap, 'min independent', best)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    check_cells(6)
    example()
