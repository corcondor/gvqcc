"""Single forbidden parity witnesses with at most 3 classes beyond the tight triple."""
from collect import *
from itertools import combinations_with_replacement as cwr
import numpy as np
from functools import lru_cache
d={}
for i,j in combinations(range(11),2):
 rows=T[i]+T[j]
 d[i,j]=rk([w&0xfffff for w in rows])-rk([w&1023 for w in rows])
@lru_cache(None)
def tab(rel):
 x=np.arange(0,64,2)
 x=x[np.array([(int(m)&rel).bit_count()%2==0 for m in x])]
 def group(typ,n):
  W=x[(x&6)==typ]
  assert len(W)==4
  M0=np.array(list(cwr(W,n)))
  return np.stack([np.sum((M0>>i^M0>>j)&1,axis=1)for i,j in combinations(range(6),2)],axis=1).astype(np.int8)
 A=group(2,5);B=group(4,4);C=group(6,4)
 return (A[:,None,None,:]+B[None,:,None,:]+C[None,None,:,:]).reshape(-1,15).T.copy()
bad={}
tried=set()
for abc in combinations(range(3,11),3):
 Z=(0,1,2)+abc
 ds=[d[i,j]for i,j in combinations(Z,2)]
 for rel in range(8,64,2):
  global_mask=sum(1<<j for i,j in enumerate(Z)if rel>>i&1)
  if global_mask in bad:continue
  tried.add(global_mask)
  a=tab(rel)
  ok=np.ones(a.shape[1],dtype=bool)
  for r,s in zip(a,ds):ok&=r>=s
  if not np.any(ok):bad[global_mask]=Z
print('parity masks investigated',len(tried))
print('forbidden',len(bad))
for k,v0 in sorted(bad.items()):print(k,loc(k),v0)
print('among initial base dual',[j for j in orth(base)if j*2 in bad])
