"""Deterministic commuting-chart route search from the measured fusion.
Each chart is a frozenset of (CX opcode, control, target) tuples.
Only call for one fixed pivot triple, with disjoint control/target union.
The returned edge transitions are exact XOR symmetric differences.
The complete compiler also verifies the physical bilinear coefficients.
"""
def route_charts(charts):
    charts = {k: frozenset(v) for k,v in charts.items()}
    assert -1 not in charts and charts
    union = set().union(*charts.values())
    assert not ({a for _,a,b in union} & {b for _,a,b in union})
    charts[-1] = frozenset()
    keys = sorted(k for k in charts if k != -1)
    dist = {(a,b):len(charts[a]^charts[b]) for a in charts for b in charts}
    def cost(r):
        return sum(dist[a,b] for a,b in zip([-1]+r,r+[-1]))
    routes = []
    for first in keys:
        r=[first]; rem=set(keys)-{first}
        while rem:
            nxt=min(rem,key=lambda i:(dist[r[-1],i],i))
            r.append(nxt); rem.remove(nxt)
        routes.append(r)
    r=min(routes,key=lambda r:(cost(r),r))
    improve=True
    while improve:
        improve=False; best=cost(r); rbest=r
        for i in range(len(r)):
            for j in range(i+1,len(r)):
                t=r[:i]+r[i:j+1][::-1]+r[j+1:]
                v=cost(t)
                if v<best:
                    best=v; rbest=t; improve=True
        r=rbest
    edges=[sorted(charts[a]^charts[b]) for a,b in zip([-1]+r,r+[-1])]
    assert sum(map(len,edges))==cost(r)
    return r,edges,cost(r)
