"""Exact checks against distinct-column enumeration. No numerical hull package."""
from itertools import combinations,permutations,product
from functools import lru_cache
from math import prod,comb
import json
import bipartite as bp
from bipartite import check

@lru_cache(None)
def direct(r, types):
    # For a fixed column multiset of size k, count the negative cycles using
    # all its column positions. Start at the first column; divide by reversal.
    k=len(types)
    def bit(t,row): return ((2*t) >> row)&1
    neg=0
    for rest in permutations(types[1:]):
        order=(types[0],)+rest
        for rows in permutations(range(r), k):
            neg+=sum(bit(order[i],rows[i]) ^ bit(order[i],rows[i-1]) for i in range(k))%2
    check(neg%2==0)
    return neg//2


def direct_point(r,c):
    cols=tuple(x for x,k in enumerate(c) for _ in range(k))
    return tuple(sum(direct(r,sub) for sub in combinations(cols,k)) for k in range(2,r+1))


def counts4(c):
    v=[0,0,0]; w=v.copy(); t=0
    for i,size in enumerate(c):
        parity=(-1)**i.bit_count()
        t+=parity*size
        dest=v if parity==1 else w
        for j in range(3): dest[j]+=size*parity*bp.character(1<<j,i)
    V,W=bp.scalar(v,v),bp.scalar(w,w)
    X,Y=V+W,prod(v)+prod(w)
    d=[a*a-b*b for a,b in zip(v,w)]
    Z=sum(i*j for i,j in combinations(d,2))-2*t*(V-W)+3*t*t
    n=sum(c)
    return bp.counts_from_signs(4,n,(X-3*n,4*Y-4*X+8*n,Z-12*Y+10*X-18*n))


def main():
    report={}
    configs=0
    for r,n in [(3,3),(3,6),(4,4),(4,5),(4,6)]:
        for c in bp.compositions(n,2**(r-1)):
            x=bp.point(r,c)
            check(x==direct_point(r,c),c,x)
            if r==4: check(x==counts4(c))
            configs+=1
    # A small independent sample in rank four (5 rows).
    for cols in [(0,1,2,3,4),(2,3,5,9,15),(0,0,1,1,9),(1,2,8,9,12)]:
        c=tuple(cols.count(i) for i in range(16))
        check(bp.point(5,c)==direct_point(5,c))
    report['all_column_multisets_direct']=configs
    report['K55_direct_samples']=4
    small={}
    for n in range(4,11):
        result=bp.compute(4,n)
        old=bp.hull(bp.generic_points(4,n))
        check(old==result,n)
        small[n]=result
    # Ordered constraints a.x <= h; compare exact oracle against *all* facets
    # at n=4,5,6, and selected generic objectives in other sizes.
    queries=0
    for r,n in [(3,6),(4,4),(4,5),(4,6),(4,8)]:
        h=small[n] if r==4 else bp.compute(r,n)
        weights=[a for a,_ in h['facets']] if r==4 and n<=6 else []
        weights += [tuple((-1)**i*(i+2) for i in range(r-1)),(1,)*(r-1)]
        for a in weights:
            out=bp.support(r,n,a)
            check(out['value']==max(bp.scalar(a,v) for v in h['vertices']),r,n,a)
            check(out['point']==direct_point(r,out['witness']))
            queries+=1
    report['support_comparisons']=queries
    target=(48,224,576); objective=(28,5,8)
    all6=[(counts4(c),c) for c in bp.compositions(6,8)]
    opt=max(bp.scalar(x,objective) for x,c in all6)
    best=[(x,c) for x,c in all6 if bp.scalar(x,objective)==opt]
    check({x for x,c in best}=={target})
    check({tuple(sorted(k for k in c if k)) for x,c in best}=={(1,1,1,3)})
    report['unequal_exposed']={'vector':target,'objective':objective,'maximum':opt,'witness_count':len(best)}
    report['K4n']=small
    for n in (12,16,20,24):report['K4n'][n]=bp.compute(4,n)
    report['K55']=bp.compute(5,5)
    for h in [*report['K4n'].values(),report['K55']]:
        h['n_vertices']=len(h['vertices']);h['n_facets']=len(h['facets'])
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
