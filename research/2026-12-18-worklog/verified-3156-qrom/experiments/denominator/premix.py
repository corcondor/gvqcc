from pre import *
from collections import Counter
S=list(map(int,r));m0=(1<<95)-1
def reduceB(b,v):
 m=0
 while v:
  k=v.bit_length()
  if k not in b:return None
  x,y=b[k];v^=x;m^=y
 return m
def prep(n):
 global A
 A=[sum(int(w)<<(64*j)for j,w in enumerate(l.split()))for l in open(f'A{n}')]
 assert len(A)==22
 A[19]^=A[5];A[20]^=A[4]
 for i in range(17):assert A[i]==sum((A[i]&m0)<<(95*j) for j in range(4))
 assert all(x&m0==0 for x in A[17:])
def iterator(n):
 prep(n)
 for u in range(1,32):
  for t in [0]+[v for v in range(u+1,32)if v<(u^v)]:
   m=ev(u,A[17:]);p=ev(t,A[17:])
   M,K=reduction([x&m for x in A[1:17]]+[x&p for x in A[1:17]]+A[17:])
   h=reduceB(M,m&p)
   if h is not None:yield u,t,h,K
if __name__=='__main__':
 for n in (0,1,3):
  print(n,Counter((not t,len(K))for u,t,h,K in iterator(n)))
