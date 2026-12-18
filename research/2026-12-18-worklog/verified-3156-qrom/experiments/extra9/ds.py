import pickle,itertools,json
from functools import lru_cache
globals().update(json.load(open('../denominator/cache.json')))
def ids(m):
 while m:yield (m&-m).bit_length()-1;m^=m&-m
def ev(m,v):
 p=0
 for j in ids(m):p^=v[j]
 return p
def add(B,x,m=0,new=0):
 while x:
  i=x.bit_length()
  if i in B:w,t=B[i];x^=w;m^=t
  else:
   if new:B[i]=x,m
   break
 return x,m
def bs(s):
 b={}
 for i,v in enumerate(s):add(b,v,1<<i,1)
 return b
def cn(A):
 B=bs(A);h=sorted(B,reverse=True)
 W=[B[k][0] for k in h]
 for i,k in enumerate(h):
  for j in range(i):
   if W[j]>>(k-1)&1:W[j]^=W[i]
 return tuple(W)
def candidates(X,k):
 b=bs(X[:k]);dest=X[k]
 for a in range(2,1<<k,2):
  z=ev(a,X)
  # b control chosen only with higher leading bit than a.
  A=b.copy();K=[]
  for i in range(1,k):
   if i==a.bit_length()-1:continue
   x,y=add(A,z&X[i],1<<(k+i),1)
   if not x:K.append(y)
  v,m=add(A,dest)
  if v:continue
  for t in range(1<<len(K)):
   w=m^ev(t,K)
   if w>>k>a:yield a,w>>k,(w^1<<k)&((1<<(k+1))-2)
def cols(gates):
 X=X0[:8]
 for a,b,c in gates:X.append((ev(a,X)&ev(b,X))^ev(c,X))
 B=bs(X)
 assert len(B)==len(X)
 O=cn([add(B,v)[1]&~1 for v in [D[2],D[3],D[4],D[5],D[6],X[6]]])
 return X,O
if __name__=='__main__':
 for i,gates in enumerate(json.load(open('../denominator/sol_gates.json'))):
  X,O=cols(gates)
  print('trial',i,O,flush=True)
  pickle.dump((X,O,{}),open('opt%d.p'%i,'wb'))
