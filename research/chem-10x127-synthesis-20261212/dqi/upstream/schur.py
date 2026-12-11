"""Research: rank-two Bezout Schur, persistent gauge, two-RHS phase contraction.
Fixed scalar path for physical compilation; exact word-level adaptive block path.
Not a raw-syndrome DQI circuit. GF(4096), modulus 0x1053.
"""
from field_reference import *
from functools import lru_cache
N=17
NODES=tuple(range(1,N+2))
def tr(x):
 t=0
 for _ in range(12):t^=x;x=mul(x,x)
 assert t in (0,1);return t
@lru_cache(None)
def derivative_weights(xs,p):
 return [mul(ev([v if j%2 else 0 for j,v in enumerate(poly([z for z in xs if z!=x]))][1:],p),inv(ev(poly([z for z in xs if z!=x]),x))) for x in xs]
# derivative evaluated at pivot using Lagrange interpolation; odd powers only.
def derive(xs,ys,p):return dot(derivative_weights(tuple(xs),p),ys)
def bracket(a,b):return mul(a[0],b[1])^mul(a[1],b[0])
def bez(A,B,xs):
 va=[ev(A,x) for x in xs];vb=[ev(B,x) for x in xs]
 da=[ev([v if j%2 else 0 for j,v in enumerate(A)][1:],x) for x in xs]
 db=[ev([v if j%2 else 0 for j,v in enumerate(B)][1:],x) for x in xs]
 return [[(mul(da[i],vb[i])^mul(va[i],db[i])) if i==j else mul(bracket((va[i],vb[i]),(va[j],vb[j])),inv(x^y)) for j,y in enumerate(xs)] for i,x in enumerate(xs)]
def solve(M,b):
 M=[r[:]+[v] for r,v in zip(M,b)];n=len(M)
 for i in range(n):
  j=next((j for j in range(i,n) if M[j][i]),None)
  if j is None:return None
  M[j],M[i]=M[i],M[j];M[i]=[mul(v,inv(M[i][i])) for v in M[i]]
  for j in range(n):
   if j!=i:
    c=M[j][i];M[j]=[v^mul(c,w) for v,w in zip(M[j],M[i])]
 return [r[-1] for r in M]
def dense_phase(A,B,u,v):
 q=solve(bez(A,B,NODES[:-1]),v)
 return None if q is None else tr(dot(u,q))
def scalar(values,u,v,persist=True):
 A,B=map(list,zip(*values));u=u[:];v=v[:];phase=0;steps=[]
 for k,p in enumerate(NODES[:-1]):
  a,b=A[k],B[k]
  if not a:return None
  t=mul(b,inv(a));r=range(k+1,N+1);rr=range(k+1,N)
  for i in r:B[i]^=mul(t,A[i])
  d=derive(NODES[k:],[0]+B[k+1:],p)
  if not d:return None
  phase^=tr(mul(mul(u[k],v[k]),inv(mul(a,d))))
  for i in r:A[i]^=mul(mul(a,inv(d)),mul(B[i],inv(NODES[i]^p)))
  for i in rr:
   c=mul(B[i],inv(mul(d,NODES[i]^p)));u[i]^=mul(c,u[k]);v[i]^=mul(c,v[k])
  if not persist:
   for i in r:B[i]^=mul(t,A[i])
  for i in r:
   c=inv(NODES[i]^p);A[i]=mul(A[i],c);B[i]=mul(B[i],c)
   if i<N:u[i]=mul(u[i],c);v[i]=mul(v[i],c)
  steps.append((k,t,d))
 final=(A[:],B[:],u[:],v[:])
 for k,t,d0 in reversed(steps):
  p=NODES[k];a,b=A[k],B[k];r=range(k+1,N+1);rr=range(k+1,N)
  for i in r:
   c=NODES[i]^p;A[i]=mul(A[i],c);B[i]=mul(B[i],c)
   if i<N:u[i]=mul(u[i],c);v[i]=mul(v[i],c)
  if not persist:
   for i in r:B[i]^=mul(t,A[i])
  d=derive(NODES[k:],[0]+B[k+1:],p);assert d==d0
  for i in r:A[i]^=mul(mul(a,inv(d)),mul(B[i],inv(NODES[i]^p)))
  for i in rr:
   c=mul(B[i],inv(mul(d,NODES[i]^p)));u[i]^=mul(c,u[k]);v[i]^=mul(c,v[k])
  for i in r:B[i]^=mul(t,A[i])
 assert list(zip(A,B))==values
 return phase,final,u,v

def adaptive(A,B,xs,u,v):
 """Exact adaptive word-level Schur; includes singular leading pivots and alternating blocks.
 Returns field pairing, not trace. No dense matrix except independent verification.
 """
 n=len(u);xs=list(xs);G=list(zip([ev(A,x) for x in xs],[ev(B,x) for x in xs]));u=u[:];v=v[:];acc=0;one=two=0
 # Last node is interpolation-only. Every step contracts actual active matrix nodes.
 while n:
  a,b=map(list,zip(*G));da=[derive(xs,a,x) for x in xs[:n]];db=[derive(xs,b,x) for x in xs[:n]]
  diag=[mul(a[i],db[i])^mul(b[i],da[i]) for i in range(n)]
  k=next((i for i,z in enumerate(diag) if z),None)
  if k is not None:
   one+=1
   for V in (xs,G,u,v):V[0],V[k]=V[k],V[0]
   p=xs[0];g=G[0];d=diag[k];acc^=mul(mul(u[0],v[0]),inv(d))
   for i in range(1,n+1):
    h=xs[i]^p;c=mul(bracket(G[i],g),inv(mul(h,d)))
    G[i]=tuple(mul(z^mul(c,w),inv(h)) for z,w in zip(G[i],g))
    if i<n:u[i]=mul(u[i]^mul(c,u[0]),inv(h));v[i]=mul(v[i]^mul(c,v[0]),inv(h))
   xs=xs[1:];G=G[1:];u=u[1:];v=v[1:];n-=1
  else:
   k=next(((i,j) for i in range(n) for j in range(i+1,n) if bracket(G[i],G[j])),None)
   if k is None:return None
   two+=1;i,j=k
   order=[i,j]+[k for k in range(n) if k not in (i,j)];xs=[xs[k] for k in order]+[xs[-1]];G=[G[k] for k in order]+[G[-1]];u=[u[k] for k in order];v=[v[k] for k in order]
   p,q=xs[:2];g,h=G[:2];det=bracket(g,h);d=mul(det,inv(p^q));acc^=mul(mul(u[0],v[1])^mul(u[1],v[0]),inv(d))
   for i in range(2,n+1):
    x=xs[i];s=x^p;t=x^q;alpha=mul(bracket(G[i],h),inv(det));beta=mul(bracket(G[i],g),inv(det))
    # New insight: alternating block update is diagonal in the two pivot generators.
    ap=mul(alpha,inv(mul(t,t)));bp=mul(beta,inv(mul(s,s)))
    G[i]=tuple(mul(ap,z)^mul(bp,w) for z,w in zip(g,h))
    if i<n:
     c=mul(mul(alpha,p^q),inv(t));e=mul(mul(beta,p^q),inv(s));iv=inv(mul(s,t));u[i]=mul(u[i]^mul(c,u[0])^mul(e,u[1]),iv);v[i]=mul(v[i]^mul(c,v[0])^mul(e,v[1]),iv)
   xs=xs[2:];G=G[2:];u=u[2:];v=v[2:];n-=2
 return acc,one,two

def fixtures(count=128):
 rng=random.Random(66120261207);data=[];rejected=0;adaptive_cases=0;one=two=0
 while len(data)<count:
  roots=rng.sample(range(1,F),35);P=poly(roots);A=[power(z,2048) for z in P[::2]];B=[power(z,2048) for z in P[1::2]]
  u=[rng.randrange(F) for _ in range(N)];v=[rng.randrange(F) for _ in range(N)];vals=[(ev(A,x),ev(B,x)) for x in NODES];exp=dense_phase(A,B,u,v)
  assert exp is not None
  z=adaptive(A,B,NODES,u,v);assert z is not None and tr(z[0])==exp;adaptive_cases+=1;one+=z[1];two+=z[2]
  s=scalar(vals,u,v);b=scalar(vals,u,v,False)
  if s is None or b is None:rejected+=1;continue
  assert s[0]==b[0]==exp and s[2:]==b[2:]==(u,v);data.append((vals,u,v,exp))
 # Forced alternating Bezout: A,B are polynomials in X^2, max degree even 16.
 # Use smaller even matrix of degree16 (n=16), not full 17 dimensional odd alternating matrix.
 alt=0;altblocks=0
 for _ in range(32):
  A=[rng.randrange(F) if j%2==0 else 0 for j in range(17)];B=[rng.randrange(F) if j%2==0 else 0 for j in range(17)]
  xs=NODES[:17];u=[rng.randrange(F) for _ in range(16)];v=[rng.randrange(F) for _ in range(16)];sol=solve(bez(A,B,xs[:-1]),v)
  if sol is None:continue
  z=adaptive(A,B,xs,u,v);assert z and z[0]==dot(u,sol);alt+=1;altblocks+=z[2]
 print(json.dumps(dict(accepted=len(data),rejected_scalar=rejected,adaptive_cases=adaptive_cases,scalar_blocks=one,alternating_blocks=two,forced_alternating_cases=alt,forced_alternating_blocks=altblocks)))
 return data
if __name__=='__main__':fixtures()
