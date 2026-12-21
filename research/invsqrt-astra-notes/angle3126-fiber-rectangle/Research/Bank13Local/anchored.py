from emit import *
from scan import *
from functools import lru_cache
class Selection:
 def __init__(self,k):
  G,M,S,R=cached(k);ex=[i for i in range(16)if not domain(G)>>i&1]
  x=ex[int(k==13)]
  L=[i for i in range(91,94)if rx(G[i],x)];assert len(L)==2
  Y=G[:]
  for i in L:Y[i]=0
  Y[94]=apply(Y,M[77][4])&apply(Y,M[77][5])
  assert not (G[94]^Y[94])&(F^mx[x])
  T=M[81:];o=S[81:];D=[v for v,i in bs(o).values()];W=bs(D);Q=orth(o,30)
  assert not any(red(W,u)[0] for u in S[53:])
  mask=(1<<98)-1
  Z=[apply(Y,u&mask)for u in R]
  for l,t in zip(T,o):
   for i in ids(t):Z[i]^=apply(Y,l[4])&apply(Y,l[5])
  E=[rx(a^b,x)for a,b in zip(Z,delta(k))]
  A=[bitver(E,y)for y in range(76)]
  assert all(not red(W,z)[0]for z in A)
  I=[j for j,z in enumerate(A)if z];print(k,x,L,len(I),Counter(A).most_common(2),flush=True)
  self.__dict__.update(locals())
 def export(self,first=35,part=0):
  d=self
  # The linear H1 enforces projection of all affine shifts into achievable outputs.
  H1=[sum(dot(d.S[i-17],q)<<j for j,q in enumerate(d.Q))for i in range(first,70)]
  N=[n<<first for n in null(H1)]
  A=d.A;I=sorted(set(d.I+list(range(0,55)))) if part==0 else [y for y in range(76) if y not in d.I]
  I=d.I+([a for a in range(76) if a not in d.I][:63-len(d.I)]) if part==0 else I
  def pr(v):return express(d.W,v)
  J=list(range(53,74))+[77]
  with open(f'g{d.k}.{part}.in','w') as f:
   print(len(N),len(I),len(d.T),len(d.D),file=f)
   print(*[pr(XX(d.S[j-17] for j in ids(v)))for v in N],file=f)
   print(*[pr(d.S[j]) for j in J],file=f)
   print(*[pr(j)for j in d.o],file=f)
   print(*[sum((pr(A[y])>>j&1)<<i for i,y in enumerate(I))for j in range(len(d.D))],file=f)
   for v in [d.M[j] for j in J]+d.T:
    for w in v[4:]:
     m=w>>70&((1<<21)-1)|((w>>94&1)<<21)
     print(sum(dot(n,w)<<i for i,n in enumerate(N)),m,sum((apply(d.Y,w)>>(d.x+16*y)&1)<<i for i,y in enumerate(I)),file=f)
  return N,I
if __name__=='__main__':
 for k in (9,10,13,14):
  s=Selection(k)
  for i in range(2):
   z,I=s.export(35,i);print(k,len(z),len(I),flush=True)
