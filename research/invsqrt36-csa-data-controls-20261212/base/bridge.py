from topo import *
from itertools import permutations,combinations_with_replacement
import json
def pack_D(D):
 out=[];bits=[]
 for i,(x,y)in enumerate(D):
  Z=trim(list(x)+[classes[i]])
  m=basis(Z)[0]
  def pack(a):return solve(m,a)<<(7*i)
  bits.append(pack(classes[i]))
  out.append([pack(a)for a in x+y])
 return [reduce(xor,v)for v in zip(*out)],bits
def mix(lane):
 q,D=table(lanes[2+lane]);q2,C=table(lanes[4+lane])
 d,bits=pack_D([(x+t,y+u)for(x,y),(t,u)in zip(D,C)])
 x=d[:3];y=d[8:11];z=d[3:8];t=d[11:]
 return x,y,z,t,bits
def matrices(lane):
 # constant-per-class offsets are granted here
 x,y,z,t,bits=mix(lane);free=basis(bits)[0]
 return [[rem(free,k)for k in w]for w in [x,y,z,t]]+[bits]
def candidates(lane):
 # enumerate B words, use complete classes 5..10. Normalize 5.
 q,D=table(lanes[2+lane]);E=list(combinations(range(3),2))
 p=[D[5][0].index(v)for v in D[5][1]]
 for T in product(E,repeat=3):
  rows=[[w for w in (range(8)if i!=5 else [0])if tuple(apply(x,T,w)[j]for j in p)==y]for i,(x,y)in enumerate(D)]
  for tail in product(*rows[5:]):
   k=tail[3]^tail[4]
   for a,b,c in product(range(8),repeat=3):
    yield [a,a^k,b,c,k,*tail],T,p
def mask(bits,w):
 return [sum(((a>>j)&1)*b for a,b in zip(w,bits))for j in range(max(w).bit_length())]
def shifts(X,T,W,bits):
 A=X.copy();B=[A.copy()];Z=[]
 for (i,j),m in zip(T,mask(bits,W)):
  u=(A[i]^A[j])&m
  Z.append(u);A[i]^=u;A[j]^=u;B.append(A.copy())
 return B,Z
def squash(U,x):
 return rem(U,x)
