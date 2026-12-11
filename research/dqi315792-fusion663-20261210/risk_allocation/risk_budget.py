"""Exact discrete risk allocation, not a DQI emitter or measured circuit cost.

Each hazard bound bounds P(reached AND dangerous nonzero residual), not merely
P(reached). For a uniformly random independent surjective binary projection
GF(2)^n -> GF(2)^k, a fixed nonzero residual collides with probability
(2^(n-k)-1)/(2^n-1). k=n is exact. Conditional uniformity must be established
on the pre-projection circuit history. No verifier seeds are used.
"""
from fractions import Fraction as F
from itertools import product
import json


def collision(n, k):
    assert 0 <= k <= n and n > 0
    return F((1 << (n-k))-1, (1 << n)-1)


def optimize(sites, budget):
    """Minimum additive integer cost under a union-bound risk constraint.
    sites: [(hazard_upper_bound, width, {rank: actual_or_proxy_cost}), ...].
    Return cost, bound, ranks. DP is exact for the supplied cost/risk model.
    """
    budget=F(budget)
    dp={0:(F(0),())}
    for p,n,costs in sites:
        p=F(p); assert 0 <= p <= 1
        next_dp={}
        for c,(r,ks) in dp.items():
            for k,w in costs.items():
                assert isinstance(w,int) and w>=0
                z=r+p*collision(n,k); new=c+w
                if z>budget: continue
                if new not in next_dp or z<next_dp[new][0]:
                    next_dp[new]=(z,ks+(k,))
        # Remove states dominated in both cost and risk.
        dp={}; best=None
        for c,(r,ks) in sorted(next_dp.items()):
            if best is None or r<best:
                dp[c]=(r,ks);best=r
        if not dp: raise ValueError('no feasible allocation')
    c=min(dp);r,ks=dp[c]
    return c,r,ks


def brute(sites,budget):
    cand=[]
    for ks in product(*(list(c) for _,_,c in sites)):
        r=sum(p*collision(n,k) for (p,n,_),k in zip(sites,ks))
        if r<=budget:cand.append((sum(c[k] for (_,_,c),k in zip(sites,ks)),r,ks))
    return min(cand)[:2]


def main():
    N=204800
    # Rigorous union bound for 99% chance of no errors across N shots.
    B=F(1,100*N)
    # Deliberately illustrative hazard probabilities and rank-only costs.
    sites=[(p,24,{k:k for k in range(25)}) for p in (F(1),F(1,1000),F(1,1000000))]
    c,r,ks=optimize(sites,B)
    assert (c,r)==brute(sites,B)
    uniform=next(k for k in range(25) if sum(p*collision(n,k) for p,n,_ in sites)<=B)
    # Compare dynamic program to exhaustive enumeration on varied small cases.
    import random
    rng=random.Random(20261210)
    for _ in range(200):
        sites0=[(F(rng.randint(1,100),100),5,{k:rng.randint(0,20) for k in range(6)}) for i in range(3)]
        b=F(rng.randint(0,100),100)
        c0,r0,_=optimize(sites0,b)
        assert (c0,r0)==brute(sites0,b)
    out={'scope':'illustrative risk allocation; not physical KMB or paid', 'shots':N,'shot_risk_budget':float(B),'hazard_bounds':[float(p) for p,_,_ in sites], 'rank_cost_proxy_only':True,'optimized_ranks':ks,'optimized_cost':c,'uniform_rank':uniform,'uniform_cost':3*uniform,'risk_upper_bound':float(r),'batch_failure_upper_bound':float(N*r),'exact_dp_vs_brute_cases':201,'native':False,'official':False,'integrated':False}
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
