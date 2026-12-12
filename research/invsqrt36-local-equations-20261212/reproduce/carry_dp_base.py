"""Finite-horizon stochastic carry-pebbling search (independent fair HMRs)."""
from itertools import combinations
from fractions import Fraction
from functools import lru_cache
import math,json

def solve(n=7,s=3,H=25):
 mask=(1<<n)-1
 def norm(S,R):return R&~(S|(S<<1)|1)&mask
 states=[];ids={}
 for pop in range(s+1):
  for p in range(n+2):
   allowed=(1<<min(p,n))-1
   for S in range(allowed+1):
    if S.bit_count()!=pop:continue
    avail=norm(S,allowed)
    R=avail
    while True:
     ids[p,S,R]=len(states);states.append((p,S,R))
     if R==0:break
     R=(R-1)&avail
 transitions=[]
 for p,S,R in states:
  meas=[];comp=[]
  for i in range(n):
   bit=1<<i
   if S&bit:
    T=S^bit;meas.append((i,ids[p,T,norm(T,R)],ids[p,T,norm(T,R^bit)]))
   elif S.bit_count()<s and i<=p and (i==0 or S&(bit>>1)):
    T=S|bit;comp.append((i,ids[max(p,i+1),T,norm(T,R)]))
  if p==n and S&(1<<(n-1)):comp.append((n,ids[n+1,S,R]))
  transitions.append((meas,comp))
 root=ids[0,0,0];goal=ids[n+1,0,0];old=[math.inf]*len(states);allpol=[]
 for h in range(H+1):
  val=[math.inf]*len(states);pol=[None]*len(states)
  for z,(meas,comp) in enumerate(transitions):
   if z==goal:val[z]=0.;pol[z]=('done',);continue
   for i,a,b in meas:
    v=(val[a]+val[b])/2
    if v<val[z]:val[z]=v;pol[z]=('m',i,a,b)
   if h:
    for i,a in comp:
     v=1+old[a]
     if v<val[z]:val[z]=v;pol[z]=('c',i,a)
  allpol.append(pol);old=val
  print(n,s,h,len(states),val[root],flush=True)
 @lru_cache(None)
 def exact(h,z):
  a=allpol[h][z];assert a is not None
  if a[0]=='done':return Fraction(0)
  if a[0]=='c':return 1+exact(h-1,a[2])
  return (exact(h,a[2])+exact(h,a[3]))/2
 print('exact',exact(H,root));return states,allpol,root,exact(H,root),norm
if __name__=='__main__':solve()
