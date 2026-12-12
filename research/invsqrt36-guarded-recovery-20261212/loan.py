"""Can we keep one more carry during the first 12 rows?
Original InvSqrt builder Syed Asad Ali. See NOTICE."""
from build import r
from quartic import mat,span,subspaces,solve
import sym
from operator import and_
from functools import reduce
from itertools import combinations
import json
def check():
    s=sym.State()
    s.apply(r[:9289])
    A=[35,16,34,21,18,1,27]
    J=A+[7]
    I=J+[9]
    assert all(not k for p in s.q for k in p)
    initial=s.q[:]
    cells=[sym.ALL]
    for j in J:
        bit=initial[j].get(frozenset(),0)
        cells=[v&~bit for v in cells]+[v&bit for v in cells]
    reachable=[i for i,v in enumerate(cells) if v]
    cells=[v for v in cells if v]
    def col(j):
        b=initial[j].get(frozenset(),0)
        assert all((v&b)in [0,v] for v in cells)
        return sum(1<<k for k,v in enumerate(cells)if v&b)
    M=(1<<len(cells))-1;X=[col(j)for j in J];T=col(9)
    words={v+256*((T>>j)&1) for j,v in enumerate(reachable)}
    missing=[k for k in range(1,512) if not any((w^k) in words for w in words)]
    assert missing==[256] and len(cells)==191
    assert not any('q9' in z.split() or 'q7' in z.split()for z in r[9289:13152])
    s.apply(r[9289:13152])
    assert all(s.q[j]==initial[j] for j in I)
    ranks=[];C=[]
    for d in range(6):
        C.extend(reduce(and_,xs,M) for xs in combinations(X,d))
        B=mat(C)
        ranks.append(len(B))
        if d==4:low=B
        assert (solve(B,T)==0)==(d==5)
    aff=span(X)
    count=hits=0
    for a,b,c,d,e in subspaces(8,5):
        count+=1
        y=aff[a]&aff[b]&aff[c]&aff[d]&aff[e]
        hits+=int(solve(low,T^y)==0)
    assert count==97155
    return dict(window=[9289,13152],rows=12,inputs=sym.N,coordinates=I,words=len(words),
                projection_kernels=missing,degree_ranks=ranks,degree=5,subspaces=count,hits=hits,
                rebuilding_paid_lower_bound=5 if not hits else 4,active_sign_lower_bound=4 if not hits else 3,
                table={i:((T>>j)&1) for j,i in enumerate(reachable)})
if __name__=='__main__':print(json.dumps(check(),indent=2))
