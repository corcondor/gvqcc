from full import *
def enumerate_AB(t,I,Q,C,k):
 from itertools import product
 q,D=data(t,I,Q,C,k)
 n=len(q);E=list(combinations(range(n),2));d=n
 def apply(x,T,w):
  v=list(x)
  for i,(a,b)in enumerate(T):
   if w>>i&1:v[a],v[b]=v[b],v[a]
  return v
 pi=[D[10][0].index(y)for y in D[10][1]]
 def match(Z):
  R=span(W)
  def rec(a):
   if len(a)==d:return a
   for v in R:
    if all(any(((w>>len(a))&1)==(v>>j&1)and all(((w>>i)&1)==(u>>j&1)for i,u in enumerate(a))for w in z)for j,z in enumerate(Z)):
     r=rec(a+[v])
     if r:return r
  return rec([])
 for T in product(E,repeat=d):
  Z=[]
  for j,(x,y)in enumerate(D):
   r=[w for w in (range(1<<d)if j!=10 else [0]) if [apply(x,T,w)[i]for i in pi]==y]
   if not r:break
   Z.append(r)
  if len(Z)==11:
   a=match(Z)
   if a:return [(q[i],q[j],v)for (i,j),v in zip(T,a)],pi
if __name__=='__main__':
 t,I,Q,C=cuts()
 for k in range(4):print(k,enumerate_AB(t,I,Q,C,k))
