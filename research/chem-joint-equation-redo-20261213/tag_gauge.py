"""Eliminate every individual Givens sign choice to obtain the feasible
shared intermediate tag functions over all 15 banks. Exact GF(2) only."""
import numpy as np,json,hashlib,collections,itertools
from pathlib import Path
z=np.load('parent/dfthcsos/submission.npz');w=z['angle_words'];edges=z['tree_edges'];n=len(w)
def echelon(rows):
 B={}
 for a,b in rows:
  while a:
   j=a.bit_length()-1
   if j not in B:B[j]=(a,b);break
   c,d=B[j];a^=c;b^=d
  else:
   if b:return None
 return B
def solution(B):
 s=0
 for j,(a,b) in sorted(B.items()):
  if ((s&a).bit_count()&1)^b:s|=1<<j
 return s
oldtags=np.stack([((w[:,j]>>5)^(w[:,j]>>6))&1 for j in range(5)],1)
allC=[];hist=collections.Counter()
for a in range(n):
 sign=[None]*76;sign[0]=0;rows=[]
 for j,(p,c) in enumerate(edges):
  v=int(w[a,j])%128; k=1<<(5+2*j);s=1<<(6+2*j)
  if sign[p] is None: # dead parent: freely choose tag via bit6
   rows.append((k^(1<<(j%5)),0))
   continue
  d=v^((-v)%128);row=k^(1<<(j%5))
  if ((d>>5)^(d>>6))&1:row^=s
  rows.append((row,0))
  P=sign[p]^k;C=P^s
  sign[p]=P if v%64!=32 else None
  sign[c]=C if v%64!=0 else None
 active=[v for v in sign if v is not None];assert active
 for v in active[1:]:rows.append((v^active[0],0))
 B=echelon(rows);assert B is not None
 # Projection to delta-tag variables: elimination of gauge variables.
 C=[v for j,(v,b) in B.items() if j<5]
 allC.append(C);hist[len(C)]+=1
oldpairs=[(0,1),(0,2),(1,2),(0,3),(1,3)]
allpairs=list(itertools.combinations(range(11),2))
def syste¶»§q«^