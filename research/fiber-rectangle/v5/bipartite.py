"""Integer-only hull and support computations for negative cycle vectors of K_{r,n}.

Examples:
  python3 bipartite.py hull 4 12
  python3 bipartite.py hull 5 5
  python3 bipartite.py support 4 6 1 -2 3
Column bits 0,...,r-2 describe minus signs after a positive first row.
The generic computation is exponential in r and polynomial in n for fixed r.
"""
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import factorial, gcd, perm, prod
from operator import xor
import argparse
import json


def check(ok, *evidence):
    if not ok:
        raise ArithmeticError(evidence)


def character(mask, g):
    return (-1)**((mask & g).bit_count())


def moments(counts):
    a = list(counts)
    h = 1
    while h < len(a):
        for start in range(0, len(a), 2*h):
            for i in range(start, start+h):
                a[i], a[i+h] = a[i]+a[i+h], a[i]-a[i+h]
        h *= 2
    return a


def row_cycles(r, k):
    for vertices in combinations(range(r), k):
        for rest in permutations(vertices[1:]):
            if rest[0] < rest[-1]:
                yield (vertices[0],)+rest


def blocks(items):
    if not items:
        yield ()
        return
    x, rest = items[0], items[1:]
    for p in blocks(rest):
        yield ((x,),)+p
        for i, block in enumerate(p):
            yield p[:i]+((x,)+block,)+p[i+1:]


@lru_cache(None)
def polynomial(r, k):
    # Project a row boundary to the last r-1 bits (the first is fixed by parity).
    accum = Counter()
    for c in row_cycles(r, k):
        edges = tuple(((1 << c[i-1]) ^ (1 << c[i])) >> 1 for i in range(k))
        for p in blocks(edges):
            term = tuple(sorted(reduce(xor, b) for b in p))
            accum[term] += prod((-1)**(len(b)-1)*factorial(len(b)-1) for b in p)
    return tuple((w, t) for t, w in accum.items() if w)


def signed_sums(r, c):
    m = moments(c)
    n = m[0]
    pairs = [((1 << a) ^ (1 << b)) >> 1 for a, b in combinations(range(r), 2)]
    s = [sum(m[i]**2-n for i in pairs)//2]
    for k in range(3, r+1):
        s.append(sum(w*prod(m[i] for i in term) for w,term in polynomial(r,k)))
    return tuple(s)


def counts_from_signs(r, n, s):
    ans = []
    for k, val in enumerate(s, 2):
        total = perm(r,k)*perm(n,k)//(2*k)
        check((total-val)%2 == 0 and abs(val) <= total, k, val)
        ans.append((total-val)//2)
    return tuple(ans)


def point(r, c):
    return counts_from_signs(r, sum(c), signed_sums(r,c))


def compositions(n, m):
    # Stars and bars with m-1 separators, not a scan of an n-letter word.
    for bars in combinations(range(n+m-1),m-1):
        yield tuple(b-a-1 for a,b in zip((-1,)+bars,bars+(n+m-1,)))


def generic_points(r,n):
    for c in compositions(n, 2**(r-1)):
        yield point(r,c)


def scalar(a,b):
    return sum(x*y for x,y in zip(a,b))


def support(r,n,weight):
    """Pair-moment oracle. Enumerate a corner per feasible 2D moment slice.
    Select integer maximizers by two exact univariate quadratic differences.
    """
    if len(weight) != r-1 or not (3 <= r <= n):
        raise ValueError('require 3 <= r <= n and r-1 integer weights')
    m = 2**(r-1)
    # The two characters correspond to subsets {0,1} and {0,2}.
    dirs = [tuple((character(1,g)+sign*character(2,g))//2 for g in range(m))
            for sign in (1,-1)]
    down = [[i for i,d in enumerate(direction) if d < 0] for direction in dirs]
    up = [[i for i,d in enumerate(direction) if d > 0] for direction in dirs]
    def obj(c):
        return scalar(point(r,c),weight)
    best = None
    slices = 0
    for i, j in product(*up):
        idx = [x for x in range(m) if x not in (i,j)]
        for reduced in compositions(n,m-2):
            c = [0]*m
            for t,x in zip(idx,reduced):
                c[t] = x
            # Canonical choice of first zero in each disjoint increasing group.
            if any(c[t] == 0 for group,limit in zip(up,(i,j)) for t in group if t < limit):
                continue
            slices += 1
            for direction,neg in zip(dirs,down):
                end = min(c[t] for t in neg)
                if end == 0:
                    continue
                def shifted(k):
                    return [x+k*d for x,d in zip(c,direction)]
                cand = {0,end}
                if end >= 2:
                    f0, f1, f2 = [obj(shifted(k)) for k in range(3)]
                    a2 = f2-2*f1+f0
                    if a2 < 0:
                        left = (a2-2*(f1-f0))//(2*a2)
                        cand.update(k for k in (left,left+1) if 0 <= k <= end)
                k = max(sorted(cand),key=lambda k:obj(shifted(k)))
                c = shifted(k)
            result = obj(c),point(r,c),tuple(c)
            if best is None or result > best:
                best = result
    return dict(value=best[0],point=best[1],witness=best[2],slices=slices)


# Four rows: omit the common minimum of each quartet, then sort the three
# remaining multiplicities. Only two relative matchings and three t values
# (endpoints and a nearest minimizer) are needed for the *whole* hull.
@lru_cache(None)
def quartets(n):
    out = []
    for x in range((n+2)//3,n+1):
        for y in range((n-x+1)//2, min(x,n-x)+1):
            z = n-x-y
            v = x+y-z,x-y+z,x-y-z
            out.append((tuple(sorted(d*d for d in v)),prod(v)))
    return out


def four_points(n):
    for a in range(n+1):
        for b in range((n-a)%4, min(a,n-a)+1, 4):
            room = (n-a-b)//4
            t0 = a-b-4*room
            for (v,p),(w,q) in product(quartets(a),quartets(b)):
                V, W = sum(v), sum(w)
                X, Y = V+W,p+q
                mid = max(0, min(room, (V-W-3*t0+12)//24))
                for other in {w,w[::-1]}:
                    i,j,k = (x-y for x,y in zip(v,other))
                    H = i*j+i*k+j*k
                    for h in {0,room,mid}:
                        t = t0+8*h
                        Z = H-2*t*(V-W)+3*t*t
                        yield counts_from_signs(4,n,(X-3*n,4*Y-4*X+8*n,Z-12*Y+10*X-18*n))


def delta(a,b):
    return tuple(x-y for x,y in zip(a,b))


def det(rows):
    if not rows: return 1
    if len(rows)==1: return rows[0][0]
    if len(rows)==2: return rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in rows[1:]]) for i,x in enumerate(rows[0]) if x)


def independent(rows,d):
    return any(det([tuple(r[i] for i in cols) for r in rows])
               for cols in combinations(range(d),len(rows)))


def facet(face,inside):
    rows=[delta(x,face[0]) for x in face[1:]]
    d=len(face)
    normal=tuple((-1)**i * det([r[:i]+r[i+1:] for r in rows]) for i in range(d))
    h=scalar(normal,face[0]); witness=scalar(normal,inside)-(d+1)*h
    check(witness != 0, face)
    div=gcd(*normal)*(-1 if witness>0 else 1)
    return tuple(x//div for x in normal),h//div


def hull(points):
    """Exact incremental triangulated boundary; strip coplanar nonvertices by rank."""
    points=sorted(set(points)); d=len(points[0]); seed=[points[0]]
    for point0 in points[1:]:
        if independent([delta(v,seed[0]) for v in seed[1:]+[point0]],d):
            seed.append(point0)
        if len(seed)==d+1: break
    if len(seed)!=d+1: raise ValueError('not full dimensional')
    inside=tuple(map(sum,zip(*seed)))
    faces={f:facet(f,inside) for f in combinations(seed,d)}
    for p in points:
        vis=[f for f,(a,h) in faces.items() if scalar(a,p)>h]
        if not vis: continue
        ridges=Counter()
        for f in vis:
            del faces[f]
            ridges.update(combinations(f,d-1))
        for ridge,count in ridges.items():
            if count==1:
                f=tuple(sorted(ridge+(p,)))
                faces[f]=facet(f,inside)
    planes=sorted(set(faces.values()))
    vertices=[]
    for p in sorted(set().union(*faces)):
        normals=[a for a,h in planes if scalar(a,p)==h]
        if any(det(list(rows)) for rows in combinations(normals,d)):
            vertices.append(p)
    # Check normalized support and dimension of every retained plane.
    for a,h in planes:
        incident=[v for v in vertices if scalar(v,a)==h]
        check(all(scalar(a,p)<=h for p in points))
        check(any(independent([delta(v,incident[0]) for v in comb],d)
                  for comb in combinations(incident[1:],d-1)))
    return {'vertices':vertices,'facets':planes}


def compute(r,n):
    if not 3<=r<=n: raise ValueError('require 3 <= r <= n')
    return hull(four_points(n) if r==4 else generic_points(r,n))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['support','hull'])
    parser.add_argument('r',type=int)
    parser.add_argument('n',type=int)
    parser.add_argument('weights',nargs='*',type=int)
    args=parser.parse_args()
    print(json.dumps(compute(args.r,args.n) if args.mode=='hull' else
                     support(args.r,args.n,args.weights),indent=2))
