import sys, mmap, collections, json
import numpy as np
from full_check import header
from live_rank import BASE
with open(sys.argv[1],'rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as m:
 q,b,n,r,ps=header(m); ops=np.frombuffer(m,'u1',ps[1][1],ps[1][0]); last={}
 counts=[]
 for a,z in zip((0,*sorted(set(BASE))),(*sorted(set(BASE)),len(ops)),strict=True):
  c=[0,0,0]
  for i in range(a,z,4_000_000):
   x=ops[i:min(z,i+4_000_000)]&127
   for k in range(48,51):
    ids=np.flatnonzero(x==k)
    c[k-48]+=len(ids)
    if len(ids):last[k]=int(i+ids[-1])
  counts.append(dict(begin=a,end=z,ccz=c[0],ccx=c[1],cswap=c[2]))
 del ops
 print(json.dumps(dict(last=last,counts=counts),indent=2))
