"""Local Boolean coordinates on the pinned 768 reachable words."""
from itertools import combinations,product
from functools import reduce,cache
from operator import xor
from pathlib import Path
import sys, json
from collections import Counter,defaultdict
def lin(X,v):
 z=0
 while v:
  k=v&-v;z^=X[k.bit_length()-1];v-=k
 return z
def inds(v):return [i for i in range(v.bit_length()) if v>>i&1]
def combine(X,L):return reduce(xor,(X[i]for i in L),0)
def basis(A):
 M={};K=[]
 for i,u in enumerate(A):
  s=1<<i
  while u and (p:=u.bit_length()) in M:
   v,r=M[p];u^=v;s^=r
  if u:M[p]=u,s
  else:K.append(s)
 return M,K
def solve(M,t):
 r=0
 while t:
  j=t.bit_length()
  if j not in M:return
  v,s=M[j];r^=s;t^=v
 return r
def rem(M,t):
 a=0
 while t:
  j=t.bit_length()
  if j in M:t^=M[j][0]
  else:v=1<<(j-1);a^=v;t^=v
 return a
def span(A):
 s=[0]
 for v in A:s+=[x^v for x in s]
 return s
def trim(A):return [A[i] for i in sorted(x.bit_length()-1 for t,x in basis(A)[0].values())]
def prod(V,d=2):
 if d==1:return V
 X=prod(V,d-1)
 if d>2:X=trim(X)
 return [x&y for x in V for y in X]
def quad(V):return [a&b for i,a in enumerate(V)for b in V[i:]]
data=json.loads(Path('base/witness.json').read_text())
EQS=json.loads(Path('base/verify.mjs').read_text().split('const eqs=')[1].split(';')[0])
def pack(k):return [(1<<len(data))-1]+[sum((r[k]>>i&1)<<j for j,r in enumerate(data)) for i in range(11)]
X,Y=map(pack,[1,2]);one=X[0];B=X[:11]
for a,b,c in EQS:B.append((combine(B,a)&combine(B,b))^combine(B,c))
assert all(B[i]==Y[j] for i,j in zip((11,12,13,15,17,19,20,21),(3,4,7,9,10,11,6,8)))
assert Y[5]==0
L=B.copy();L[2]=Y[2];L[5]=Y[1]
E=[0,2,5,11,12,13,15,17,19,20,21]
J=[4,6,7,14,16,18]
H=[1,3,9]
def inspect(live):
 V=[L[i] for i in live]
 print('states',live)
 for d in [2,3,4,5]:
  m=basis(prod(V,d))[0]
  z=[rem(m,t)for t in L];K=basis(z)[1]
  print(d,len(m),[inds(k) for k in K if k.bit_length()-1 not in live])
if __name__=='__main__':
 for live in [E,E+J,E+J+H,E+H]:inspect(live)
 for j in H+J:
  print('remove',j)
  for d in [2,3,4,5]:
   v=[L[i]for i in E+H+J if i!=j];m=basis(prod(v,d))[0]
   if solve(m,L[j])!=None:print('degree',d);break
