"""Affine-constrained low-rank alternating forms over GF(2)."""
from core import *
def setup(U,y):
 n=len(U)
 ij=list(combinations(range(1,n),2))
 G,K=basis(U+[U[i]&U[j] for i,j in ij])
 z=solve(G,y)
 if z is None:return
 def polar(x):
  m=[0]*n
  for p in inds(x>>n):
   i,j=ij[p];m[i]^=1<<j;m[j]^=1<<i
  return tuple(m)
 return polar(z),[polar(h) for h in K]
def outer(n,a,b):
 return tuple((a if (b>>i)&1 else 0)^(b if (a>>i)&1 else 0) for i in range(n))
def add(M,N):
 return tuple(a^b for a,b in zip(M,N))
def join(M):
 n=len(M)
 return sum(v<<(i*n) for i,v in enumerate(M))
def split(m,n):
 return tuple(m>>(n*i)&((1<<n)-1) for i in range(n))
def low(M,K,limit):
 """Enumerate all alternating representatives with rank <= 2 limit, once each."""
 n=len(M);v=join(M);KK=[join(k) for k in K]
 if not limit:
  if solve(basis(KK)[0],v)!=None:yield (0,)*n
  return
 if len(K)<=3:
  for k in span(KK):
   T=split(v^k,n)
   if len(trim(T))<=2*limit:yield T
  return
 fixed=[x for x in M]
 for k in K:
  for i,u in enumerate(k):fixed[i]&=~u
 pivots=[(i,j) for i,u in enumerate(fixed) for j in inds(u) if i<j]
 if limit==1:
  # Fix a single row a. A rank-two matrix with row i = a != 0
  # equals a wedge b, where b_i=1, b_j=0 at any pivot a_j=1.
  D,i=min(((basis([k[i] for k in K]),i) for i in range(n)
           if M[i] or any(k[i] for k in K)),
          key=lambda t:(len(t[0][0]),solve(t[0][0],M[t[1]])!=None))
  H=[lin(KK,p) for p in D[1]]
  A=[KK[p.bit_length()-1] for _,p in D[0].values()]
  for u in span(A):
   w=v^u
   a=w>>(n*i)&((1<<n)-1)
   if not a:
    yield from low(split(w,n),[split(x,n) for x in H],1)
    continue
   j=(a&-a).bit_length()-1
   t=w^join(outer(n,a,1<<i))
   F=[join(outer(n,a,1<<k)) for k in range(1,n) if k not in (i,j)]
   G,Z=basis(H+F);h=solve(G,t)
   if h is not None:
    for m in span(Z):
     yield split(w^lin(H,(m^h)&((1<<len(H))-1)),n)
  return
 if not pivots:
  # Partition into disjoint cosets, using the last kernel direction to fix a bit.
  h=K[-1];i=next(i for i,r in enumerate(h) if r);z=h[i]&-h[i]
  W=[add(k,h) if k[i]&z else k for k in K[:-1]]
  for a in [M,add(M,h)]:yield from low(a,W,limit)
  return
 def proj(i,j):return [(k[i]<<n)|k[j] for k in K]
 i,j=min(pivots,key=lambda p:len(basis(proj(*p))[0]))
 D,Z=basis(proj(i,j));A=[KK[p.bit_length()-1] for _,p in D.values()]
 H=[lin(KK,p) for p in Z]
 assert len(A)+len(H)==len(K)
 W=[split(x,n) for x in H]
 for u in span(A):
  w=v^u
  a=w>>(n*i)&((1<<n)-1);b=w>>(n*j)&((1<<n)-1)
  f=outer(n,a,b);r=w^join(f)
  for N in low(split(r,n),W,limit-1):yield add(N,f)
def decomp(T):
 n=len(T)
 A=trim(T)
 if len(A)==2:
  yield tuple(A)+(0,0)
  return
 assert len(A)==4
 for a,b in combinations(sorted(span(A)[1:]),2):
  if a^b<b:continue
  t=trim(add(T,outer(n,a,b)))
  if len(t)==2:yield (a,b,*t)
def pairs(U,y,counts):
 R=setup(U,y);n=len(U)
 if R is None:return
 counts['quadratic']+=1
 M,K=R;S=basis(U+[y])[0]
 reps={}
 for F in low(M,K,2):
  rank=len(trim(F));counts['rank'+str(rank)]+=1
  assert rank==4
  for a,b,c,d in decomp(F):
   x=lin(U,a)&lin(U,b)
   z=lin(U,c)&lin(U,d)
   f=solve(S,y^x^z);assert f!=None and f<1<<n
   key=rem(S,x)
   counts['splits']+=1
   assert key!=0
   reps.setdefault(key,(x,[(inds(a),inds(b),[]),(inds(c),inds(d),inds(f)+[n])]))
 counts['children']+=len(reps)
 yield from reps.values()
