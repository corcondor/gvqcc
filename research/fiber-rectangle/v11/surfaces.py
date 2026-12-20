"""Explicit arc, torus and higher-genus constructions (standard library)."""
from itertools import combinations, permutations, product
from collections import Counter
from math import prod


def adjacency(n, edges):
    adj = [set() for i in range(n)]
    for u,v in edges:
        assert u != v and v not in adj[u]
        adj[u].add(v)
        adj[v].add(u)
    assert all(len(a)==3 for a in adj)
    return adj


def check_polyhedral_connectivity(adj):
    n = len(adj)
    for pair in combinations(range(n), 2):
        todo = set(range(n)).difference(pair)
        stack = [todo.pop()]
        while stack:
            new = adj[stack.pop()] & todo
            todo -= new
            stack.extend(new)
        assert not todo


def heawood():
    # Integers 0..6 are points and 7..13 are lines.
    edges = [(i, 7+(i-j)%7) for i in range(7) for j in (0,1,3)]
    adj = adjacency(14, edges)
    faces = [[i, 7+i, (i+1)%7, 7+(i+5)%7, (i+5)%7, 7+(i+4)%7] for i in range(7)]
    darts = [(u,v) for face in faces for u,v in zip(face, face[1:]+face[:1])]
    assert sorted(darts) == sorted(edges+[(v,u) for u,v in edges])
    for v in range(14):
        turns = [(a,c) for f in faces for a,b,c in zip(f[-1:]+f[:-1], f, f[1:]+f[:1]) if b==v]
        assert len(turns)==3 and all(a != c for a,c in turns)
    assert 14-len(edges)+len(faces)==0
    assert all(len(adj[i] & adj[j])==1 for i,j in combinations(range(7),2))
    return edges,faces


def genus_example(g):
    if g < 1:
        raise ValueError('g must be positive')
    edges, faces = heawood()
    base = {tuple(sorted((u+14*i,v+14*i))) for i in range(g) for u,v in edges}
    colors = [(i % 14)//7 for i in range(14*g)]
    joins = []
    def ports(i, f):
        ends = []
        for k in range(1-f, 6, 2):
            u, v = [14*i+faces[f][j%6] for j in (k,k+1)]
            base.remove(tuple(sorted((u,v))))
            t = len(colors)
            colors.extend([colors[v],colors[u]])
            base.update((tuple(sorted((u,t))),(t,t+1),tuple(sorted((t+1,v)))))
            ends += [t,t+1]
        return ends
    for i in range(g-1):
        a, b = ports(i,1), ports(i+1,0)
        # Reverse cyclic order, keeping opposite bipartition colors.
        matching = list(zip(a, [b[-j%6] for j in range(6)]))
        joins.append(matching)
        base.update(matching)
    assert len(colors) == 26*g-12 and all(colors[u]!=colors[v] for u,v in base)
    adj = adjacency(len(colors), sorted(base))
    return dict(genus=g, vertices=len(adj), edges=sorted(base), seams=joins)


def rim_example():
    edges = []
    for j in range(3):
        for i in range(6):
            x = 6*j+i
            edges += [(x,6*j+(i+1)%6),(x,18+i)]
    return edges


def rim_count(edges):
    # Check the contraction by incidence matching. Barred labels differ by 1.
    adj = adjacency(24,edges)
    options = []
    for i in range(6):
        options.extend(permutations((2*((i-1)%6)+1, 2*i, 12+2*i)))
        options.append((13+2*i,)*3)
    nbrs = [sorted(a) for a in adj]
    allowed = {(i,x): {t for t in options if t[i]==x} for i in range(3) for x in range(24)}
    def count(assign):
        if len(assign)==24:
            return 1
        # Extend along a boundary vertex with fewest admissible local patterns.
        choices = None
        for u in {v for a in assign for v in adj[a] if v not in assign}:
            cand = set(options)
            for i,v in enumerate(nbrs[u]):
                if v in assign:
                    cand &= allowed[i,assign[v][nbrs[v].index(u)] ^ 1]
            if not cand:
                return 0
            if choices is None or len(cand)<len(choices):
                choices, node = cand,u
        return sum(count(assign | {node:t}) for t in choices)
    return sum(count({0:t}) for t in options)


def cfi(H, twist=False):
    # Even middle triples followed by six outer vertices in each gadget.
    edges = []
    for u, nbr in enumerate(H):
        for m,x in enumerate(((0,0,0),(0,1,1),(1,0,1),(1,1,0))):
            for j,b in enumerate(x):
                edges.append((10*u+m,10*u+4+2*j+b))
    first = True
    for u,nbr in enumerate(H):
        for i,v in enumerate(sorted(nbr)):
            if u < v:
                j = sorted(H[v]).index(u)
                for b in (0,1):
                    edges.append((10*u+4+2*i+b,10*v+4+2*j+(b ^ int(first and twist))))
                first = False
    return adjacency(10*len(H),edges)


def isomorphisms(G,H):
    # Equal order only: local covers are isomorphisms. Propagate the bijection.
    assert len(G)==len(H)
    def go(f, waiting):
        if not waiting:
            assert len(f)==len(G)
            return 1
        v,*rest = waiting
        new = [a for a in G[v] if a not in f]
        choices = H[f[v]].difference(f.values())
        if len(new)!=len(choices):
            return 0
        total = 0
        for y in permutations(choices):
            g = f | dict(zip(new,y))
            if all((b in G[a])==(g[b] in H[g[a]]) for a in new for b in g):
                total += go(g,rest+new)
        return total
    return sum(go({0:i},[0]) for i in range(len(H)))


def spin_test(G, shifted):
    # Signed subset construction from realize.tex, Corollary 4.
    spins, cubic = [], Counter()
    for v in range(len(G)):
        for size in range(0 if shifted else 1,4):
            for subset in combinations(sorted(G[v]),size):
                sign = (-1)**(3-size)
                support = [(v,u) for u in subset]+([(-1,-1)] if shifted else [])
                spins.append((support,1 if shifted else sign))
                for t in product(support,repeat=3):
                    cubic[t] += sign
    assert {k:v for k,v in cubic.items() if v} == Counter(t for v in range(len(G))
                       for t in permutations((v,u) for u in G[v]))
    weights = Counter()
    for row,sign in spins:
        dual = {(b,a) for a,b in row}
        for col,other in spins:
            weights[sign*other*len(dual.intersection(col))] += 1
    assert set(weights) == ({1,2} if shifted else {-1,0,1})
    return dict(states=len(spins),entries=dict(sorted(weights.items())))


def check():
    E,faces = heawood()
    H = adjacency(14,E)
    lines = {frozenset(H[j]) for j in range(7,14)}
    perms = sum(all(frozenset(p[x] for x in a) in lines for a in lines)
                for p in permutations(range(7)))
    assert perms == 168 and isomorphisms(H,H)==336
    data = []
    for g in range(1,6):
        G = genus_example(g)
        check_polyhedral_connectivity(adjacency(G['vertices'],G['edges']))
        data.append([g,G['vertices'],len(G['edges'])])
    K4 = adjacency(4,combinations(range(4),2))
    Y = cfi(K4)
    direct, crossed = isomorphisms(Y,Y), isomorphisms(cfi(K4,True),Y)
    assert (direct,crossed)==(192,0)
    rim = rim_count(rim_example())
    assert rim > 0
    return dict(heawood=dict(faces=faces,covers=2*perms,CFI_difference=2**8*336),
                genus_vertices_edges=data,rim_contraction=rim,
                CFI_K4=dict(even=direct,odd=crossed),
                heawood_spin_targets=[spin_test(cfi(H),s) for s in (False,True)])


if __name__ == '__main__':
    import json, argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--genus',type=int)
    args = p.parse_args()
    if not __debug__:
        raise SystemExit('Assertions required')
    print(json.dumps(check() if args.genus is None else genus_example(args.genus), indent=2))
