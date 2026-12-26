"""Exact path-span test at *fixed annular width*, loops and multiedges allowed.

The tensors are in covariant coordinates and K is the inverse metric on slots.
This is not a uniform cutoff algorithm. Costs grow quickly with width.
"""
from collections import defaultdict, deque
from fractions import Fraction as Q
from itertools import product
import ten


def inv(a):
    d = len(a)
    rows = [x+[Q(v) for v in y] for x,y in zip(a,ten.eye(d))]
    for j in range(d):
        k = next(k for k in range(j,d) if rows[k][j])
        rows[j], rows[k] = rows[k], rows[j]
        rows[j] = [v/rows[j][j] for v in rows[j]]
        for i in range(d):
            if i != j:
                rows[i] = [v-rows[i][j]*w for v,w in zip(rows[i],rows[j])]
    return [row[d:] for row in rows]


def arrows(K,T,width):
    d = len(K)
    G = inv(K)
    def labels(n):
        return product(range(d),repeat=n)
    def family(m,n,core,name):
        nonzero = {ij:v for ij,v in core.items() if v}
        for pad in range(width+1-max(m,n)):
            for left in range(pad+1):
                mat = {}
                for t in labels(pad):
                    for (x,y),v in nonzero.items():
                        mat[t[:left]+x+t[left:],t[:left]+y+t[left:]] = v
                yield m+pad,n+pad,mat,f'{name}:{left}'
    yield from family(0,2,{((a,b),()): K[a][b] for a,b in labels(2)},'cup')
    yield from family(2,0,{((),(a,b)): G[a][b] for a,b in labels(2)},'cap')
    for j in range(4):
        core = {}
        for x in labels(3-j):
            for y in labels(j):
                v = 0
                for z in labels(3-j):
                    w = T[z+y]
                    for k,l in zip(x,z):
                        w *= K[k][l]
                    v += w
                core[x,y] = v
        yield from family(j,3-j,core,'T'+str(j))


def multiply(a,b):
    # sparse dictionary: (output word, input word) -> value
    rows, out = defaultdict(list), defaultdict(int)
    for (m,c),v in b.items():
        rows[m].append((c,v))
    for (r,m),v in a.items():
        for c,w in rows[m]:
            out[r,c] += v*w
    return {k:v for k,v in out.items() if v}


def independent(pivots, candidate):
    row = dict(candidate)
    while row:
        key = min(row)
        scale = row[key]
        if key not in pivots:
            pivots[key] = {k:Q(v)/scale for k,v in row.items()}
            return True
        for k,v in pivots[key].items():
            z = row.get(k,0)-scale*v
            if z:
                row[k] = z
            else:
                row.pop(k,None)
    return False


def sweep(K,T,width):
    if width < 0 or not K:
        raise ValueError('Need width >= 0 and positive dimension')
    d = len(K)
    paths = deque()
    pivots = defaultdict(dict)
    moves = defaultdict(list)
    for a,b,X,tag in arrows(K,T,width):
        moves[a].append((b,X,tag))
    for n in range(width+1):
        paths.append((n,n,{(x,x):Q(1) for x in product(range(d),repeat=n)},()))
    count = 0
    while paths:
        start,level,mat,tags = paths.popleft()
        if not independent(pivots[start,level],mat):
            continue
        count += 1
        for end,op,tag in moves[level]:
            value = multiply(op,mat)
            if end == start and tag.startswith('T'):
                tr = sum(v for (i,j),v in value.items() if i == j)
                if tr:
                    return dict(width=width, passes=False, start=start, path=tags+(tag,), trace=str(tr))
            if value:
                paths.append((start,end,value,tags+(tag,)))
    return dict(width=width,passes=True,path_span_dimension=count)


if __name__ == '__main__':
    import json, argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('width', type=int, choices=range(5))
    ap.add_argument('--case', choices=sorted(ten.CASES), default='prism-blind')
    args = ap.parse_args()
    print(json.dumps(sweep(*ten.prepare(ten.CASES[args.case]), args.width),indent=2))
