from scank import *
def proj(Q,v):
    for p in sorted(Q,reverse=True):
        if v>>p&1:v^=Q[p][0]
    return v
def extend(pref,pt):
    T=basis(tensor(p,t) for u, v, t in pref for p in (u,v))
    assert len(T)==180
    opts={}
    for u,v in itertools.combinations(U,2):
        ker=oker(tuple(pt[u]+pt[v]))
        p=[proj(T,tensor(u,t))for t in ker]
        q=[proj(T,tensor(v,t))for t in ker]
        if max(rank(p),rank(q))==0 or min(rank(p),rank(q))<1:continue
        for j in range(1,1<<len(ker)):
            a,b=apply(p,j),apply(q,j)
            if a and b and a!=b:opts.setdefault(tuple(sorted([a,b])),[]).append((u,v,apply(ker,j)))
    return opts
