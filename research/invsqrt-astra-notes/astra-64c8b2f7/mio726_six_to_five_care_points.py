import markerReplay as M
from collections import Counter
import numpy as np
M.K=['']+M.read('child726.kmb')
X=list(map(int,np.unique(np.r_[np.arange(1,1025),np.linspace(1,3133452,4096,dtype=int)])))
Q=next(tuple(q) for k,g,p,h,q,b in M.replay(X,0,12205) if k==12205)
V={}
for j in range(len(X)):
 r,h=[Q[i]>>j&1 for i in (28,14)]
 v=tuple(Q[i]>>j&1 for i in (18,15,9,8,10))
 V.setdefault((h,r),Counter())[v]+=1
def rank(vec):
 A={}
 for a in vec:
  while a:
   n=a.bit_length()
   if n not in A:A[n]=a;break
   a^=A[n]
 return len(A)

print({k:[32+sum(z<<i for i,z in enumerate(x))for x in v]for k,v in V.items()})
