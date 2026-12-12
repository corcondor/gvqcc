from relax import *
from itertools import combinations
def cone():
 t,I,Q,C=cuts()
 W=[norm(sum(((Q[0][a]&c)==c)<<i for i,c in enumerate(C)))for a in (13,17,28,29,23)]
 V={canon(W[:4])}
 for j in range(2):
  T=set()
  for w in V:
   u=span(w);M=basis(w)[0]
   for x in {rem(M,a&b)for a,b in combinations(u,2)}-{0}:T.add(canon(w+(x,)))
  V=T
 return sorted(v for v in V if not rem(basis(v)[0],W[4]))
def feasible(q,D,W):
 n=len(q);E=list(combinations(range(n),2));k=n if n<5 else 7
 from itertools import product
 def apply(x,T,w):
  v=list(x)
  for i,(a,b)in enumerate(T):
   if w>>i&1:v[a],v[b]=v[b],v[a]
  return v
 pi=[D[10][0].index(y)for y in D[10][1]]
 for T in product(E,repeat=k):
  if any(a>b and not set(a).intersection(b)for a,b in zip(T,T[1:])):continue
  Z=[]
  for j,(x,y)in enumerate(D):
   r=[w for w in (range(1<<k)if j!=10 else [0]) if [apply(x,T,w)[i]for i in pi]==y]
   if not r:break
   Z.append(r)
  if len(Z)!=11:continue
  for p in Z[9]:
   allowed=[a for a in span(W)if a>>9&1]
   opts=[set(w&p for w in z)for z in Z]
   for z in product(allowed,repeat=p.bit_count()):
    v=inds(p)
    if all(sum(((u>>j)&1)<<r for r,u in zip(v,z))in opts[j]for j in range(9)):
     return True
 return False
def data(t,I,Q,C,k):
 J=[[1,3,5,7],[2,4,6,8],[9,10,11],[12,13,14],[15,16,17,18,19,20,21],[22,23,24,25,26,27,28]][k]
 q=[[4,6,2,10],[19,5,11,33],[0,15,22],[3,15,32],[12,15,16,21,26],[15,18,20,34,35]][k]
 x=[Q[J[0]][i]for i in q]
 Y=Q[J[-1]];a,b=map(lambda x:int(x[1:]),t[I[J[-1]]].split()[2:])
 y=[Y[i]^((Y[a]^Y[b])&Y[23]) if i in (a,b)else Y[i]for i in q]
 return q,[([u&c for u in x],[u&c for u in y])for c in C]
if __name__=='__main__':
 V=cone();print(len(V))
 t,I,Q,C=cuts()
 for k in (0,2):
  q,D=data(t,I,Q,C,k)
  V=[v for v in V if feasible(q,D,v)]
  print(k,len(V))
 print(V)
