import json, numpy as np, random, hashlib,time
from pathlib import Path
z=np.load('parent/dfthcsos/submission.npz'); W=z['angle_words']; edges=z['tree_edges']; n=len(W); ar=np.arange(n); M=75; start=time.time()
# Exact commutation: keep order of every pair of rotations sharing a wire.
pred=[set(j for j in range(i) if set(edges[i])&set(edges[j])) for i in range(M)]
tag=W[:,::5] # check all five tag functions are consistent by slot.
tagcheck=[bool(np.all(((W[:,j::5]>>5)^(W[:,j::5]>>6))&1 == (((W[:,j]>>5)^(W[:,j]>>6))&1)[:,None])) for j in range(5)]
assert all(tagcheck)
def legal(P):
 loc={q:i for i,q in enumerate(P)}
 return all(q%5==i%5 and all(loc[v]<i for v in pred[q]) for i,q in enumerate(P))
# mixed-difference matrix on fully specified address fibers; lower bound on
# a fixed 3+8 separated bilinear model (not KMB paid).
def grid(X):
 Y=[b for b in range(11) if b not in X]
 x=sum(((ar>>b)&1)<<i for i,b in enumerate(X)); y=sum(((ar>>b)&1)<<i for i,b in enumerate(Y))
 G=np.full((8,256),-1,dtype=int);G[x,y]=ar
 return G[:,np.all(G>=0,axis=0)]
Xs=[(4,5,6),(4,5,7),(4,6,7),(5,6,7)]
Gs=[grid(X) for X in Xs]
def rank(v):
 B={}
 for x in v:
  while x:
   p=x.bit_length()-1
   if p not in B:B[p]=x;break
   x^=B[p]
 return len(B)
def cols(D,G):
 a=D[G];b=a[1:]^a[:1]^a[1:,:1]^a[:1,:1]
 v=((b[:,:,:,None]>>np.arange(6))&1).transpose(1,0,2,3).reshape(len(G[0]),210)
 return [int.from_bytes(x,'little') for x in np.packbits(v,axis=1,bitorder='little')]
cache={}
def cost(A,B):
 key=tuple(A)+t¶»§q«^