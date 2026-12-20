"""A 24-vertex pair of cubic bipartite 3-connected graphs, using a C3 gate.

Pure Python 3, no dependencies. The rotor response is cyclic in its 3 pins, so
fully symmetric either with two spins (every triple has equal entries somewhere)
or with Potts weights of any size (responses depend only on the equality pattern).
Hence the two matchings give the same P2 and Tutte polynomial. The caller in verify.py
checks the graph properties and the unequal P3 specialization by exact counts.
"""
from itertools import combinations, permutations, product
from math import prod

# Each row encodes neighbors on the opposite side, in {0,...,m-1}.
# In the rotor columns 0,1,2 stand for X0,X1,X2 and 3,4,5 for Y0,Y1,Y2.
# First three rows of either fragment are the degree-two pins.
ROTOR = ('03','14','25','034','145','253','012')
STATOR = ('02','14','34','012','013','234')
B = ((1,1,0),(1,1,1),(0,1,0))
SPINS = tuple(product(range(3),repeat=3))
PERMS = tuple(permutations(range(3)))
DIRECT, CROSS = (0,1,2), (1,0,2)


def neighbors(rows):
    return tuple(tuple(i for i,row in enumerate(rows) if str(j) in row)
                 for j in range(len(rows)-1))


def fragment(rows):
    """Response by fixing pins and summing remaining rows (at most 3^4)."""
    cols=neighbors(rows)
    common={s:sum(prod(B[x][y] for x in s) for y in range(3)) for s in SPINS}
    return {s:sum(prod(common[tuple((s+t)[i] for i in col)] for col in cols)
                   for t in product(range(3),repeat=len(rows)-3)) for s in SPINS}


def join(R,T,matching):
    return sum(R[s]*T[t]*prod(B[s[i]][t[matching[i]]] for i in range(3))
               for s in SPINS for t in SPINS)


def graph(stator,matching):
    edges=[]
    for side,rows in [('r',ROTOR),('s',stator)]:
        for i,row in enumerate(rows):
            for j in row:
                x,y=side+'b'+str(i),side+'w'+j
                edges.append((x,y) if side=='r' else (y,x))
    edges.extend(('rb'+str(i),'sb'+str(j)) for i,j in enumerate(matching))
    return edges


def check(edges):
    left,right=map(set,zip(*edges))
    assert left.isdisjoint(right) and len(edges)==len(set(edges))
    V=left|right
    adj={x:set() for x in V}
    for u,v in edges:
        adj[u].add(v)
        adj[v].add(u)
    assert all(len(adj[x])==3 for x in V)
    for k in range(3):
        for deleted in combinations(V,k):
            todo=V.difference(deleted)
            stack=[todo.pop()]
            while stack:
                new=adj[stack.pop()]&todo
                stack.extend(new)
                todo.difference_update(new)
            assert not todo
    return len(V)


def pairs():
    R = fragment(ROTOR)
    assert all(R[s] == R[s[1:]+s[:1]] for s in SPINS)
    for rows, expected in [(STATOR, (84925102, 84925105)), (ROTOR, (387389922, 387389949))]:
        T = fragment(rows)
        data = {}
        for m, answer, label in zip((DIRECT, CROSS), expected, ('direct', 'cross')):
            edges = graph(rows, m)
            n = check(edges)
            z = join(R, T, m)
            assert z == answer
            data[label] = dict(edges=edges, value=z)
        yield dict(n=n, matrix=B, rotor=[R[s] for s in PERMS], stator=[T[s] for s in PERMS], **data)


if __name__ == '__main__':
    import json
    print(json.dumps(list(pairs()), indent=1))
