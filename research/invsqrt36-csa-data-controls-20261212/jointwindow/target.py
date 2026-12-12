"""Two-lane exact projected table. Derived from InvSqrt, Syed Asad Ali."""
from itertools import combinations
import sys
def basis(V):
 M={};out=[]
 for x in V:
  v=x
  while v and v.bit_length()in M:v^=M[v.bit_length()]
  if v:M[v.bit_length()]=v;out.append(x)
 return M,out
def red(M,v):
 while v and v.bit_length()in M:v^=M[v.bit_length()]
 return v
def span(X):
 v=[0]
 for x in X:v+=[x^q for q in v]
 return v
def rows(k):
 z=[sum(((v>>j)&1)<<v for v in range(64)) for j in range(6)]
 def diag(v):return v*sum(1<<(64*h) for h in range(3))
 G=[((1<<64)-1)<<(64*h)for h in range(3)]+[diag(v)for v in z]
 A=[diag(v)for v in z[:3]+[0]+z[3:]+[0]]
 for a,b,c in [(0,1,6),(4,5,6),(2,3,4),(6,7,4),(0,2,2),(4,6,2),(1,3,2),(5,7,2)][:k]:
  h=sum(G[t]for t in range(3)if c>>t&1)
  v=h&(A[a]^A[b]);A[a]^=v;A[b]^=v
 G=[sum(G[:3])]+G[1:]
 return G,basis(G+A)[1][9:]
def close(k):
 U,A=rows(k);T=basis(U+A)[0];assert len(T)==15
 dims=[9]
 while True:
  F=basis(U)[0];W=span(U)[2::2];Z=set()
  for a,b in combinations(W,2):
   if red(F,a&b)and not red(T,a&b):Z.add(a&b)
  if not Z:break
  U=basis(U+sorted(Z))[1];dims.append(len(U))
 print(k,dims,'target',len(T),flush=True);assert dims[-1]<len(T)
if __name__=='__main__':
 if len(sys.argv)>1:
  for R in rows(8):
   print(len(R))
   for y in R:print(*[y>>(64*j)&((1<<64)-1)for j in range(3)])
 else:
  for j in (7,8):close(j)
