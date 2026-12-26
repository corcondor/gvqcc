from mat import *
Z=[Z67,Z45]
def pools(line):
    s,rnd,side,z,c,*a=map(int,line.split())
    P=[apply(Z[j//11],v)for j,v in enumerate(a[6:])]
    assert rank(P)==22 and not any((p&r).bit_count()&1 for p in P for r in diffs)
    pt=[eval_p(P,i)for i in range(128)]
    G=[]
    for u in U:
        for v in range(1,128):
            if v&7 and v<(v^u):
                G.extend((u,v,t)for t in orth(pt[u]+pt[v],30))
    assert len(G)==sum(a[:6])
    return s,P,pt,G

def lift(G):return [tensor(p,t)for p,q,t in G],[tensor(q&7,t)for p,q,t in G]
