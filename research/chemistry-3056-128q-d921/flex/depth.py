from profilebank import *
import random
def ranklayers(k,U,L=None,attempts=500):
 if L is None:L=U[:17]
 assert U[0]==M
 B=bs(L);C=bs(U);s=[len(L)];ops=[]
 rng=random.Random(917+k)
 def rem(x):
  for i in pc:
   if x>>i&1:x^=C[i][0]
  return x
 pc=sorted(C,reverse=True)
 while len(B)<len(C):
  P=[];X=[];n=len(L)
  A=[[0]*n for i in range(n)]
  for i,x in enumerate(L):
   for j,y in enumerate(L[:i]):A[i][j]=A[j][i]=rem(x&y)
  for i in range(n+attempts):
   m=1<<i if i<n else rng.getrandbits(n)
   a=apply(L,m)
   W=[apply(row,m) for row in A]
   for mask in null(W):
    b=apply(L,mask);z=a&b
    if add(B,z)[0]:
     assert not red(C,z)[0]
     P.append((m,mask));X.append(z)
   if len(B)==len(C):break
  if not X:break
  L=L+X;ops.append(P);s.append(len(L))
 print(k,s,len(C),flush=True)
 return L,ops
if __name__=='__main__':
 import sys
 k=int(sys.argv[1]);ranklayers(k,read(k)[0])
