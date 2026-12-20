"""Part X: reproducible finite tests with Python integers. No observations are asymptotic tests."""
import json
from itertools import combinations, product
from math import prod
from functools import lru_cache
from collections import Counter
import four
import treecheck


def direct_theta(A, h):
    """Sum out the middle spins of each CFI half; glue six ordinary link matrices.
    No minors, tensor factorization, or four-state formula used for this gap.
    """
    s = len(A)
    colors = range(s)
    states = list(product(colors, repeat=6))
    @lru_cache(None)
    def star(x, y, z):
        return sum(h[i]*A[i][x]*A[i][y]*A[i][z] for i in colors)
    half = {t: prod(h[c] for c in t)*prod(star(t[i], t[2+j], t[4+k])
               for i, j, k in product((0, 1), repeat=3) if (i+j+k) % 2 == 0) for t in states}
    w = half
    for i in range(6):
        w = {t: sum(A[t[i]][x]*w[t[:i]+(x,)+t[i+1:]] for x in colors) for t in states}
    return sum(w[t]*(half[t]-half[(t[1], t[0])+t[2:]]) for t in states)


def exterior(A, h, degree=3):
    s = len(A)
    pairs = list(combinations(range(s), 2))
    K = [[A[i][k]*A[j][l]-A[i][l]*A[j][k] for k, l in pairs] for i, j in pairs]
    @lru_cache(None)
    def f(z):
        return sum(h[i]*prod(A[i][j] for j in z) for i in range(s))
    H = {}
    for t in product(range(len(pairs)), repeat=degree):
        v = [1, 1]
        for bits in product((0, 1), repeat=degree):
            v[sum(bits) % 2] *= f(tuple(pairs[i][1-b] for i, b in zip(t, bits)))
        weight = prod(h[i]*h[j] for i, j in (pairs[x] for x in t))
        if weight*(v[0]-v[1]):
            H[t] = weight*(v[0]-v[1])
    return H, K


def check_parity():
    A = [[0,1,1],[1,1,0],[1,0,0]]
    cases = {}
    for h in ([1,1,1], [3,1,1]):
        H, K = exterior(A, h)
        assert K == [[-1,-1,-1], [-1,-1,0], [-1,0,0]]
        assert H == ({(2,2,2):-1} if h[0] == 1 else {(0,0,0):54,(2,2,2):-27})
        tests = {}
        for name, n, edges in [('theta', 2, [(0,1)]*3), ('K4', 4, list(combinations(range(4),2))),
                               ('K33', 6, list(product(range(3), range(3,6))))]:
            raw = sum(prod(H[t] for t in colors)*prod(K[colors[i][0]][colors[j][0]] for i,j in edges)
                      for colors in product(H, repeat=n))
            scale = 27**n if h[0] == 3 else 1
            assert raw % scale == 0
            tests[name] = raw//scale
        assert list(tests.values()) == ([0,0,0] if h[0] == 1 else [0,-16,48])
        assert direct_theta(A, h) == 0
        cases[str(h)] = tests
    potts = {}
    for v in (-1,1,4):
        A = [[1+v*(i == j) for j in range(4)] for i in range(4)]
        gap = direct_theta(A, [1]*4)
        a = (4-v)*(v+2)**2
        b = 16+12*v+3*v*v
        # The theta base has six flows and even-subgraph polynomial 1+3z².
        assert gap == 4*v**9*a*a*6*(b*b*(4+v)**3+3*v**6*(4+v))
        potts[v] = gap
    H4,_ = exterior([[1+(i == j) for i in range(3)] for j in range(3)], [1]*3, 4)
    val = sum(c*(-1)**t.count(1) for t, c in H4.items())
    assert val == -33188631
    return dict(scaled_contractions=cases, theta_four_state_gaps=potts, four_leg_channel=val)


def colors():
    out = {}
    for name, faces in four.EXAMPLES.items():
        result = four.solve(faces, True)
        edges, _, adj = four.face_system(faces)
        # Count a second time, directly on the vertices, with a fixed color at 0.
        order = sorted(adj, key=lambda x: -len(adj[x]))
        chosen = {order[0]: 0}
        def extend(i):
            if i == len(order):
                return 1
            j = order[i]
            total = 0
            for x in set(range(4))-{chosen.get(v) for v,_ in adj[j]}:
                chosen[j] = x
                total += extend(i+1)
                del chosen[j]
            return total
        assert result['proper_vertex_colorings'] == 4*extend(1)
        assert all(result['coloring'][a] != result['coloring'][b] for a,b in edges)
        out[name] = result
    # A triangulated but non-spherical cycle system need not meet the hypothesis.
    try:
        four.solve([(i,(i+1)%4,4+i) for i in range(4)])
        raise AssertionError('Insufficient cycle span went undetected')
    except ValueError as err:
        assert 'cycle space' in str(err)
    return out


def view_check():
    # For each four-vertex graph and a degree cut, compare directly computed
    # ordered profiles with extraction from the coefficient table of P4.
    n = 4
    E = list(combinations(range(n),2))
    tests = 0
    for mask in range(1 << len(E)):
        edges = [e for i,e in enumerate(E) if mask >> i & 1]
        adj = treecheck.adjacency(n, edges)
        hist = treecheck.profile(n, edges, 4)
        for t in range(3):
            expected = Counter()
            def profile(v):
                return (len(adj[v]), sum(len(adj[j]) <= t for j in adj[v]))
            for a,b in product(range(n),repeat=2):
                if a != b:
                    expected[profile(a),profile(b),int(b in adj[a])] += 1
            actual = Counter()
            for mon,c in hist.items():
                na,nb,nx,ny,aa,ab,ax,ay,bb,bx,by,xx,xy,yy = mon
                if na != 1 or nb != 1:
                    continue
                da,db = ab+ax+ay, ab+bx+by
                deg = [len(adj[v]) for v in range(n)]
                deg.remove(da)
                deg.remove(db)
                low = [x for x in deg if x <= t]
                if len(low) != nx or sum(low) != ax+bx+2*xx+xy:
                    continue
                actual[(da,ax+ab*(db<=t)),(db,bx+ab*(da<=t)),ab] += c
            assert actual == expected
            tests += 1
    return tests


def link_witness():
    from itertools import permutations
    n = 8
    record = []
    for extra in ((3, 6), (4, 6)):
        negative = {(0,4), (1,4), (0,5), (2,5), (1,6), (2,6), extra}
        links = [0]*n
        def sign(i, j):
            return -1 if tuple(sorted((i, j))) in negative else 1
        vector = []
        for size in range(3, n+1):
            count = 0
            for v in combinations(range(n), size):
                for tail in permutations(v[1:]):
                    if tail[0] > tail[-1]:
                        continue
                    w = (v[0], *tail, v[0])
                    if prod(sign(i,j) for i,j in zip(w, w[1:])) == -1:
                        count += 1
                    elif size == 3:
                        for i in v:
                            links[i] += 1
            vector.append(count)
        # Short-coordinate recovery via singleton scores on the links.
        recovered = {}
        for j in range(3, 8):
            total = 0
            for u in range(n):
                def link(a, b):
                    return sign(u, a)*sign(a, b)*sign(u, b)
                outside = set(range(n))-{u}
                for path in permutations(outside, j-1 if j < 5 else j-3):
                    term = prod(link(a, b) for a, b in zip(path, path[1:]))
                    if j >= 5:
                        rest = outside-set(path)
                        term *= prod(sum(link(end, v) for v in rest) for end in (path[0], path[-1]))
                    total += term
            if j >= 5:
                total -= (n-j+2)*recovered[j-2]
            recovered[j] = total
            assert total == prod(range(n-j+1,n+1))-4*j*vector[j-3]
        total = 0
        for u in range(n):
            def B(a, b):
                return sign(u, a)*sign(a, b)*sign(u, b)
            outside = set(range(n))-{u}
            for a,e,b in permutations(outside, 3):
                for c,d in combinations(outside-{a,e,b}, 2):
                    rest = outside-{a,b,c,d,e}
                    rows = prod(sum(B(end, v) for v in rest) for end in (a,e))
                    # Here b is the singleton in both probes; in the first
                    # display of links.tex exchange b and c in the summation.
                    total += rows*(B(c,b)*B(d,b)*(B(a,c)+B(a,d))*(B(e,c)+B(e,d))
                                   - B(a,b)*B(e,b)*B(c,d)*(B(b,c)+B(b,d)))
        assert total-(n-6)*recovered[6] == prod(range(1,9))-32*vector[5]
        graph = {}
        for i, a in product(range(n), [-1,1]):
            graph[i, a] = {(j, a*sign(i,j)) for j in range(n) if i != j}
        for (i, a), neighbors in graph.items():
            assert len(neighbors) == n-1
            assert sum(v in graph[u] for u,v in combinations(neighbors,2)) == links[i]
        record.append(dict(negative_cycles=vector, negative_triangle_degrees=sorted(21-x for x in links)))
    assert record[0]['negative_cycles'] == record[1]['negative_cycles']
    assert record[0]['negative_triangle_degrees'] != record[1]['negative_triangle_degrees']
    return record


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run without -O')
    print(json.dumps(dict(parity=check_parity(), four_color=colors(),
                          trees=treecheck.check(), degree_view_cases=view_check(), links=link_witness()), indent=2))
