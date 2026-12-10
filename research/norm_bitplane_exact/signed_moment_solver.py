from array import array
from functools import lru_cache
import itertools, math, random, struct, hashlib, json
N=4095;Q=889;C=N*12
E=[1]*(2*N);L=[-1]*4096
for i in range(N):
 a=E[i];L[a]=i;E[i+N]=a
 if i+1<N:E[i+1]=(a<<1)^(0x1053 if a&2048 else 0)
assert len(set(E[:N]))==N
def m(a,b):return E[L[a]+L[b]] if a and b else 0
def pw(a,k):return 1 if not k else E[L[a]*k%N] if a else 0
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
U=[E[65*j] for j in range(63)]
SUB=[a for a in range(4096) if pw(a,64)==a]
P=next(c for c in itertools.combinations(range(12),6) if len({sum(((a>>i)&1)<<j for j,i in enumerate(c)) for a in SUB})==64)
@lru_cache(None)
def cols(a):return tuple(m(a,1<<i) for i in range(12))

def inv(x):assert x;return pw(x,-1)
def solve_count(u,r,odd):
 if not r:return [1]
 assert len(odd)==(r+1)//2
 p={0:r&1};p.update({2*j+1:v for j,v in enumerate(odd)})
 for k in range(1,r+1):
  if k not in p:p[k]=m(p[k//2],p[k//2])
  p[-k]=m(pw(p[k],64),pw(u,-k))
 a=[[p[i-j] for j in range(1,r+1)]+[p[i]] for i in range(1,r+1)]
 for j in range(r):
  k=next(k for k in range(j,r) if a[k][j]);a[k],a[j]=a[j],a[k]
  z=inv(a[j][j]);a[j]=[m(x,z) for x in a[j]]
  for i in range(r):
   if i!=j and a[i][j]:
    z=a[i][j];a[i]=[x^m(z,y) for x,y in zip(a[i],a[j])]
 return [a[j][-1] for j in reversed(range(r))]+[1]
def poly(xs):
 G=[1]
 for u in xs:
  B=[0]*(len(G)+1)
  for i,v in enumerate(G):B[i]^=m(u,v);B[i+1]^=v
  G=B
 return G
def quartic(u,xs):
 s=t=0
 for x in xs:s^=x;t^=pw(x,3)
 A=t^pw(s,3);a=m(pw(s,64),inv(u));B=m(pw(A,64),pw(u,-3));D=m(s,B)^m(a,a)
 V=e4=1
 for i,x in enumerate(xs):
  e4=m(e4,x)
  for y in xs[i+1:]:V=m(V,x^y)
 assert D and m(D,pw(e4,2))==V
 d=inv(D);e2=m(m(A,B)^m(a,s),d);e4=m(m(s,s)^m(a,A),d);e3=m(a,e4)
 return [e4,e3,e2,s,1]
def main():
 rgen=random.Random(20261210);checks=four=0
 for j,u in enumerate(U):
  pool=[E[j+63*k] for k in range(65)];assert all(pw(x,65)==u for x in pool)
  for r in range(36):
   for trial in range(4):
    xs=rgen.sample(pool,r);odd=[]
    for k in range(1,r+1,2):
     s=0
     for x in xs:s^=pw(x,k)
     odd.append(s)
    want=poly(xs);assert solve_count(u,r,odd)==want
    if r==4:assert quartic(u,xs)==want;four+=1
    checks+=1
 print(json.dumps(dict(scope="supplied unweighted moments and count, CPU not raw syndrome",count=checks,quartic_determinant_checks=four,errors=0)))
if __name__=="__main__":main()
