"""Independent checks for the order enumeration and local-flip identities."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'v3'))
from certificates import path_dp, require, edge


def partitions(n, cap):
    if n==0:
        yield ()
    for i in range(1,min(n,cap)+1):
        for x in partitions(n-i,i):
            yield (i,)+x


def rank(rows):
    pivots={}
    for row in rows:
        while row:
            i=row.bit_length()
            if i not in pivots:
                pivots[i]=row
                break
            row ^= pivots[i]
    return len(pivots)


def burnside(n):
    # Switch vertex 0's incident edges positive. A permuted non-root edge is
    # renormalized by adding the two edges to the image of the root over F2.
    coords={e:1<<i for i,e in enumerate(combinations(range(1,n),2))}
    def bit(i,j): return coords.get(edge(i,j),0)
    total=0
    for part in partitions(n,n):
        p=[]
        for length in part:
            start=len(p)
            p+=list(range(start+1,start+length))+[start]
        rows=[m ^ bit(p[i],p[j]) ^ bit(p[0],p[i]) ^ bit(p[0],p[j]) for (i,j),m in coords.items()]
        divisor=prod(k**m*factorial(m) for k,m in Counter(part).items())
        total+=factorial(n)//divisor * 2**(len(rows)-rank(rows))
    require(total%factorial(n)==0)
    return total//factorial(n)


def canon(n,neg):
    # Compare examples only, using vertex triangle degrees, then exhaustive
    # permutations inside equal-degree groups. No C++ canonical code is used.
    triples={t for t in combinations(range(n),3) if sum(e in neg for e in combinations(t,2))%2}
    d=[sum(x in t for t in triples) for x in range(n)]
    groups=[[i for i,v in enumerate(d) if v==a] for a in sorted(set(d))]
    best=None
    for parts in product(*(permutations(g) for g in groups)):
        p=sum(parts,())
        code=tuple(tuple(sorted(t)) in triples for t in combinations(p,3))
        if best is None or code<best:best=code
    return best


def check_local():
    # Full switch-normalized K6 cube with u=0, v=1. Test the three path sums.
    n=6; R=range(2,n); E=list(combinations(range(1,n),2)); good=0
    for signs in product((-1,1),repeat=len(E)):
        w=dict(zip(E,signs))
        def z(i,j):return w.get(edge(i,j),1)
        def g(i,j):return z(i,j) if i!=j else 0
        b=[z(i,1) for i in R]
        sums=[sum(prod(z(i,j) for i,j in zip(p,p[1:]))*z(p[-1],1)
                  for p in permutations(R,k)) for k in (1,2,3)]
        calc=[sum(b),sum(g(i,j)*z(j,1) for i,j in product(R,repeat=2)),
              sum(g(i,j)*g(j,k)*z(k,1) for i,j,k in product(R,repeat=3))-(n-3)*sum(b)]
        require(sums==calc)
        if not any(sums):good+=1
    return {'root_normalized_signings':2**len(E),'vanishing_3_4_5':good}


def main():
    source=json.loads((HERE/'fibers.json').read_text())
    results=[]
    for obj in source['orders']:
        n=obj['n'];I=burnside(n);N=obj['N_n']
        dist={int(k):v for k,v in obj['fiber_size_distribution'].items()}
        require(I==obj['I_n']==sum(k*v for k,v in dist.items()),n)
        require(sum(dist.values())==N and max(dist)==obj['max_fiber'])
        require(I-dist[1]==obj['classes_in_nonsingleton_fibers'])
        if max(dist)>1:
            cert=obj['largest_fiber_example']; canonical=set()
            for g in cert['negative_edge_sets']:
                neg={tuple(e) for e in g}
                require(path_dp(n,neg)==cert['b'])
                canonical.add(canon(n,neg))
            require(len(canonical)==max(dist),n)
        results.append((n,I,N,I-N))
    require([t[0] for t in results]==list(range(3,12)))
    if len(sys.argv)>1:
        other=json.loads(Path(sys.argv[1]).read_text())['orders']
        require(len(other)==len(results))
        for a,b in zip(source['orders'],other):
            for key in ('n','I_n','N_n','fiber_size_distribution','max_fiber','classes_in_nonsingleton_fibers'):
                require(a[key]==b[key],key)
    print('n, I_n (Burnside), N_n, deficit:')
    for row in results:print(*row)
    print(check_local())

if __name__=='__main__':main()
