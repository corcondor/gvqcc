"""Exact rational cost frontier; projections are not official scores."""
from fractions import Fraction as F
import json
T=F('333238.01297851565');Q=889;R0=F('1.1912604648115832');R3=F('1.2055843238398525');C=F('305022264877.43474');S=33.47371
P=[103,102,100,97,96,95,94]
def cost(q,t,r):return r*q*q*t
def target(q,r):return C/(q*q*r)
def objective(q,t,r):return S*float(C/cost(q,t,r))**(1/3)
def sweep(base_paid,sites,qs,repeat=R0):
    # Disjoint lifetimes only; width0 and expected weights must be supplied.
    # Relative to measured local 103-paid mode, not a measured QV2 splice.
    out=[]
    for q in qs:
        if any(site['width0']>q for site in sites):continue
        modes=[min(6,q-s['width0']) for s in sites]
        gain=sum(F(str(s['weight']))*(P[0]-P[k]) for s,k in zip(sites,modes))
        t=base_paid-gain
        out.append(dict(q=q,modes=modes,gain=str(gain),cost=str(cost(q,t,repeat))))
    return sorted(out,key=lambda x:F(x['cost']))
if __name__=='__main__':
    assert sweep(T,[{'width0':889,'weight':1}]*100,range(889,896))[0]['q']==889
    r=sweep(T,[{'width0':883,'weight':1},{'width0':886,'weight':1},{'width0':889,'weight':1}],[889])[0]
    assert r['modes']==[6,3,0] and r['gain']=='15'
    table=[]
    for q in range(889,896):
        table.append(dict(width=q,break_even_zero=float(target(q,R0)),break_even_three=float(target(q,R3)),min_saving_vs_qv2_same_r=float(T*(1-F(Q*Q,q*q))),projection_320k_zero=objective(q,320000,R0)))
    print(json.dumps(dict(reference_q=Q,reference_paid=float(T),zero_error_cost=float(cost(Q,T,R0)),normalized_comparator=float(C),table=table,official_new_score=False),indent=2))
