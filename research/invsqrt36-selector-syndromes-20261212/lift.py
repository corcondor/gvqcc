"""Alternate output directions with affine lifts. Original InvSqrt builder Syed Asad Ali."""
from core import *
def km(U,w):
 M=basis(quad(U))[0];F=basis([rem(M,w&u)for u in U])[1]
 return M,F
def lams(U,w):
 M,F=km(U,w)
 for z in span(F)[1:]:
  if solve(basis([lin(U,z)&u for u in U])[0],lin(U,z)&w) is not None:yield 1^z
def prod2(U,w):
 M,F=km(U,w)
 if solve(M,w) is None:return
 assert F[0]==1
 V=[lin(U,f) for f in F[1:]];N=basis(U)[0];t=rem(N,w)
 D=[[rem(N,x&y)for x in V]for y in V]
 Z=span(F[1:]);A=[0]*len(V);i=0
 for k in range(1,len(Z)):
  b=k&-k;i^=b
  A=[v^s for v,s in zip(A,D[b.bit_length()-1])]
  G,K=basis(A);j=solve(G,t)
  if j is None:continue
  for f in span(K):
   c=j^f
   if i<c<(i^c):
    x,y=Z[i],Z[c];w0=solve(N,w^(lin(U,x)&lin(U,y)))
    assert w0 is not None
    yield x,y,w0
def serialize(U,w):
 for z in lams(U,w):
  L=lin(U,z);V=[L&u for u in U];M,K=basis(V)
  assert len(K)==1
  I=sorted(k.bit_length()-1 for v,k in M.values())
  T=[V[j]for j in I];W=[1<<j for j in I];num=0
  for x,y,b in prod2(T,L&w):
   num+=1
   x=lin(W,x);y=lin(W,y)
   for dx,dy in product(span(K),repeat=2):
    h=lin(U,x^dx)&lin(U,y^dy)
    k=solve(basis(U+V)[0],w^(L&h))
    assert k is not None
    yield h,(x^dx,y^dy),(z,k>>len(U),k%(1<<len(U)))
  print('lambda',inds(z),'n',num,flush=True)
def hit(U,w):
 return next(prod2(U,w),None)
def test(U):
 Y3=B[19:22]
 for d,expect in [(2,[1]),(3,[1,6,7])]:
  M=basis(prod(U,d))[0]
  assert [i for i in range(1,8) if solve(M,lin(Y3,i)) is not None]==expect
 N=basis(U+Y3)[0];H={};G={}
 for target in [6,7]:
  w=lin(Y3,target)
  print('target',target,flush=True)
  for h,eq1,eq2 in serialize(U,w):
   k=rem(N,h)
   H.setdefault(k,(h,eq1,eq2))
   V=U+[h,w]
   for i in [1,2,3]:
    t=lin(Y3,i);p=hit(V,t)
    if p is None:continue
    z=lin(Y3,(i%3)+1);q=hit(V+[t],z)
    if q is None:continue
    G.setdefault(k,(target,eq1,eq2,i,p,(i%3)+1,q))
 print('all intermediates, survivors',len(H),len(G))
 for k,g in G.items():print('old',rem(N,B[18])==k,g)
 assert len(H)==67 and len(G)==4
 return G
if __name__=='__main__':test(B[:18])
