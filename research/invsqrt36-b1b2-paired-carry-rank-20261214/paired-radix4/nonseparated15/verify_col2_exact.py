"""Standalone exact exclusion for 5-AND networks on one fixed Radix-4 chart."""
from itertools import combinations
def insert(B,v,c=0):
 while v:
  p=v.bit_length()-1
  if p not in B:B[p]=v,c;return True,c
  w,m=B[p];v^=w;c^=m
 return False,c
def basis(a):
 B={}
 for i,v in enumerate(a):insert(B,v,1<<i)
 return B
def nb(a):return sorted(((p,v) for p,(v,c) in basis(a).items()),reverse=True)
def red(v,B):
 for p,w in B:
  if v>>p&1:v^=w
 return v
def span(a):
 V=[0]
 for v in a:V += [w^v for w in V]
 return V
N=1024;one=(1<<N)-1
A=[one]+[sum((k>>i&1)<<k for k in range(N)) for i in range(10)]
T=[0]*4
for k in range(N):
 e,t,c,x2,x3,x4,Q1,Q2,Q3,Q4=[k>>i&1 for i in range(10)]
 u=0;out=[];Q=[Q1,Q2,Q3,Q4]
 for j,x in enumerate([x2,x3,x4]):
  z=Q[j+1]^t^u
  c^=(x^c)&(z^c);u=(e^u)&(Q[j+1]^Q[j]);out.append(u^c)
 for j,v in enumerate([out[0],out[1],u,c]):T[j]|=v<<k
assert len(basis(A+T))-len(A)==4
Q2=A+[a&b for a,b in combinations(A[1:],2)]
Q3=Q2+[a&b&c for a,b,c in combinations(A[1:],3)]
assert len(basis(Q2))==56 and len(basis(Q3))==176
assert len(basis(Q2+T))==59 and len(basis(Q3+T))==179
W=nb(A+T);V=span(A);groups={};planes=0
for a in range(2,len(V),2):
 for b in range(a+2,len(V),2):
  if a^b<b:continue
  p=V[a]&V[b];groups.setdefault(red(p,W),[]).append(p);planes+=1
assert 0 not in groups and planes==174251 and len(groups)==174241
# Rank-one classes are closed by the cubic exterior-product argument in README.
# The remaining classes are checked by exact product-space closure.
low=0;exceptions=[]
for g in groups.values():
 B=basis(A);cur=A[:]
 for p in g:
  if insert(B,p)[0]:cur.append(p)
 if len(cur)==len(A)+1:low+=1;continue
 assert len(cur)==len(A)+2
 ambient=nb(A+T+[g[0]]);checks=0
 while True:
  found=False;V=span(cur)
  for m in range(2,len(V),2):
   checks+=1;K={};v=V[m]
   for j,w in enumerate(cur):
    ind,rel=insert(K,red(v&w,ambient),1<<j)
    if not ind and rel:
     p=v&V[rel]
     if insert(B,p)[0]:cur.append(p);found=True;break
   if found:break
  if not found:break
 assert len(cur)==len(A)+2 and checks==4095
 exceptions.append(checks)
assert low==174231 and len(exceptions)==10
print('PASS: 174241 external cosets excluded, 40950 exact residual factor tests; no 5-AND network for this fixed chart.')
