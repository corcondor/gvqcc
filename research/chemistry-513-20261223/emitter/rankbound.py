"""Lower-bound peak width for the fixed early T92 followed by pure-H growth.
Retirements are unrestricted, no triangular closure need be shown here.
Both delayed low directions may arrive as arbitrary linear combinations.
"""
from inner import *
import json,itertools
from functools import lru_cache
def run(D):
    rows=D['rows']
    def lift(a):return sum(1<<j for i in ids(a)for j in rows[i].values())
    def lo(q):return sum(1<<j for row in rows for i,j in row.items()if int(i) and q>>(int(i)-1)&1)
    p2,p3=[lift(D[f'p{i}_199'])for i in (2,3)]
    x,y,z=addresses[4],addresses[5]^p2,addresses[6]^p3
    L7=[x,y,z,x&y,x&z,y&z,x&y&z]
    B7=bs(L7)
    F=list(map(lift,D['fix14_199']))+addresses[4:7]
    hi=[(lift(u),lift(v))for u,v in zip(D['hu_199'],D['hv_199'])]
    low=[(lo(p),lo(q))for p,q,t in D['gates']]
    mixed=[[m^n for m,n in zip(h,s)] for h,s in zip(hi,low)]
    S=F+[lift(a)for a in D['U81_199']]+[p2,p3]+[x,y,z,y&z,x&y&z]+[v for g in hi[:31] for v in g]+[hi[31][0]]
    B=bs(S)
    def img(v):return red(B,v)[0]
    assert all(not img(v) for g in mixed[:31] for v in g)
    Z=F+[v for g in mixed[31:] for v in g]
    d=rank(S+Z)
    assert d==141 and len(B)==96
    rr=null(Z)
    P=[tuple(img(t) for t in gh+gl) for gh,gl in zip(hi[31:],low[31:])]
    R=[tuple(sum((r>>(17+2*i+j)&1)<<k for k,r in enumerate(rr))for j in range(2))for i in range(64)]
    # As the base R has 5..6 independent dependencies, removing a paired
    # coordinate kills exactly the rank of the corresponding dual projection.
    states={0:((),())};log=[]
    for k in range(1,10):
        nxt={}
        lowpk=999;edges=0
        for done,(A,T)in states.items():
            b=bs(A);right=len(Z)-2*(k-1)-len(rr)+len(T)
            for j in ids(((1<<64)-1)^done):
                W=b.copy()
                for v in P[j]:add(W,v)
                pk=len(B)+len(W)+right-d
                lowpk=min(lowpk,pk)
                if pk>99:continue
                edges+=1
                key=done|(1<<j)
                if key in nxt:continue
                w=[q for q,_ in W.values()]
                z=[q for q,_ in bs(list(T)+list(R[j])).values()]
                nxt[key]=(w,z)
        log.append([k,lowpk,edges,len(nxt)])
        print(D['bank'],log[-1],flush=True)
        states=nxt
        if not states or len(states)>14000:break
    return dict(bank=D['bank'],rank_S=len(B),rank_R=rank(Z),rank_full=d,frontier=log,impossible=not bool(states))
if __name__=='__main__':
    import sys
    for path in sys.argv[1:]:
        d=json.load(open(path));out=run(d)
        Path(__file__).with_name(f"rank{d['bank']}.json").write_text(json.dumps(out,indent=2))
