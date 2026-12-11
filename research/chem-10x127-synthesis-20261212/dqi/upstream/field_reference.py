"""Full raw-syndrome rational interpolation experiment over the DQI field.
No host-supplied locator, numerator or degree. Regular 70-node chart only.
"""
import random,json
from functools import lru_cache
F=4096; M=F-1; MOD=0x1053; EX=[]; LG=[-1]*F; x=1
for i in range(M):
 assert LG[x]==-1; EX.append(x); LG[x]=i; x<<=1
 if x&F:x^=MOD
assert x==1;EX*=2

def mul(a,b):return EX[LG[a]+LG[b]] if a and b else 0
def inv(a):return EX[M-LG[a]] if a else 0
def power(a,n):return EX[LG[a]*n%M] if a else int(n==0)
def ev(a,x):
 y=0
 for v in reversed(a):y=mul(y,x)^v
 return y
def prod(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,v in enumerate(a):
  for j,w in enumerate(b):c[i+j]^=mul(v,w)
 return c
def lin(a,b):
 c=[0]*max(len(a),len(b))
 for i,v in enumerate(a):c[i]^=v
 for i,v in enumerate(b):c[i]^=v
 return c
def poly(nodes):
 g=[1]
 for t in nodes:g=prod(g,[t,1])
 return g
def dot(a,b):
 v=0
 for x,y in zip(a,b):v^=mul(x,y)
 return v
def synd(roots,amps):
 out=[0]*70
 for x,a in zip(roots,amps):
  for j in range(70):a=mul(a,x);out[j]^=a
 return out
@lru_cache(None)
def _input_matrix(nodes):return tuple(tuple(poly(nodes[:i]+nodes[i+1:])) for i in range(70))
def input_matrix(nodes):return [list(r) for r in _input_matrix(tuple(nodes))]
def gauss(A):
 A=[r[:] for r in A];n=len(A);ops=[]
 for i in range(n):
  j=next(j for j in range(i,n) if A[j][i])
  if i!=j:A[i],A[j]=A[j],A[i];ops.append(('W',i,j))
  z=inv(A[i][i]);A[i]=[mul(v,z) for v in A[i]];ops.append(('L',i,z))
  for j in range(n):
   if i!=j and A[j][i]:
    z=A[j][i];A[j]=[v^mul(z,w) for v,w in zip(A[j],A[i])];ops.append(('A',i,j,z))
 assert A==[[int(i==j) for j in range(n)] for i in range(n)];return ops

def decode(S,nodes):
 G=poly(nodes);y=[inv(dot(S,row)) for row in input_matrix(nodes)]
 initial_zeros=sum(v==0 for v in y);bad=initial_zeros
 for i in range(69):
  for j in range(i+1,70):
   v=y[i]^y[j];bad+=not v;y[j]=mul(nodes[i]^nodes[j],inv(v))
 A=[y[-1]];B=[1]; bad_recon=0
 for i in range(68,-1,-1):
  bad_recon+=ev(A,nodes[i])==0
  A,B=lin([mul(y[i],a) for a in A],prod([nodes[i],1],B)),A
 assert len(A)==36 and A[-1]==1 and len(B)==35
 return A,B,G,bad,bad_recon

def expected_polys(roots,amps,G):
 P=poly(roots);N=[0]*len(roots)
 for i,(x,a) in enumerate(zip(roots,amps)):
  h=poly(roots[:i]+roots[i+1:]);c=mul(mul(a,x),ev(G,x))
  for j,v in enumerate(h):N[j]^=mul(c,v)
 return P,N

def phase(A,B,G,masks):
 p=0;roots=[]
 for i,x in enumerate(EX[:M]):
  if ev(A,x)==0:
   d=mul(mul(x,ev([A[j] if j%2 else 0 for j in range(1,36)],x)),ev(G,x))
   p^=(mul(ev(B,x),inv(d))&masks[i]).bit_count()&1;roots.append(x)
 return p,roots

def test():
 rng=random.Random(20261207);nodes=list(range(70));mat=input_matrix(nodes);G=poly(nodes)
 accepts=0; fails=0; clean=[]; totals={};tests=0
 for w in [0,1,2,5,15,25,34,35]:
  cases=128 if w==35 else 8;ok=bad=0;zero=0
  for k in range(cases):
   roots=rng.sample(EX[:M],w);amps=[rng.randrange(1,F) for _ in roots];S=synd(roots,amps)
   A,B,G,b,r=decode(S,nodes);valid=(w==35 and not b and not r and not set(roots)&set(nodes))
   if valid:
    ep,en=expected_polys(roots,amps,G);assert A==ep and B==en,(A,ep,B,en);ok+=1;clean.append((roots,amps,S))
   else:bad+=1
   zero+=int(b>0 or r>0);tests+=1
  totals[w]={'valid':ok,'not_in_regular_chart':bad,'zero_denominators':zero,'cases':cases}
 print(json.dumps(totals,indent=2));return clean,totals
if __name__=='__main__':test()
