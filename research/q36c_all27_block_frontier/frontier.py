# SPDX-License-Identifier: Apache-2.0
"""Exhaustive segmentation bound for the 27 actual degree transitions in #596.
Costs only the normalized transfer model, not a physical schedule."""
from fractions import Fraction as F
import json
N=27
def direct(j,k):
    return k*(8+j)+k*(k-1)//2
def build(k):
    return k*k+2*k-5
def apply(j,k):
    return 4*(6+j+k)-2
blocks=[(j,k,direct(j,k),build(k),apply(j,k)) for j in range(N) for k in range(3,N-j+1)]
assert len(blocks)==325
maxrho=max((F(s-b-a,b),j,k) for j,k,s,b,a in blocks)
assert maxrho==(F(13,25),19,8)
assert sum(s>b+a for j,k,s,b,a in blocks)==75
def solve(rho):
    dp=[(F(0),[])]
    for end in range(1,N+1):
        best=(dp[-1][0]+direct(end-1,1),dp[-1][1]+[1])
        for k in range(3,end+1):
            j=end-k
            c=dp[j][0]+(1+rho)*build(k)+apply(j,k)
            if c<best[0]:
                best=(c,dp[j][1]+[k])
        dp.append(best)
    return dp[-1]
assert direct(0,N)==567
for rho in [F(0),F(1,4),F(1,2),F(13,25),F(3,4),F(1)]:
    c,p=solve(rho)
    print(json.dumps({"cleanup_fraction":str(rho),"field_products":str(c),"modeled_CCX_saving":str(42*(567-c)),"partition":p}))
assert solve(F(1))[0]==567
assert solve(F(0))[0]==516
assert solve(F(13,25))[0]==567
