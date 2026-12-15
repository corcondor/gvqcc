import numpy as np
import markerReplay as M
import json
from pathlib import Path
M.K=['']+M.read('child726.kmb')
import inspect
P=inspect.getsource(M.replay).replace("q=[sum(((x>>j)&1)<<i for i,x in enumerate(xx))for j in range(22)]+[0]*14","a=np.asarray(xx,dtype=np.uint32); q=[int.from_bytes(np.packbits((a>>j)&1,bitorder='little').tobytes(),'little')for j in range(22)]+[0]*14")
M.__dict__['np']=np
exec(P,M.__dict__)
from itertools import combinations
X=np.unique(np.r_[np.arange(1,16385),np.linspace(1,3133452,4096,dtype=int)])
B=(1<<len(X))-1
D={k:tuple(q)for k,g,p,h,q,b in M.replay(X,0,26018) if k in (25970,25976,25982,25995,26001,26018)}
Q=D[25995];A=(B^Q[33])&(B^Q[10]);C=(B^Q[20])&(B^Q[12]);R=Q[8];U=(B^Q[11])&(B^Q[2])
T={'q25':Q[25],'cor31':(U&Q[25])^(C&R),'q31plus':Q[31]^(U&Q[25])^(C&R),'F':A&C&R}
def fit(P,omit,target,n):
 v=[(str(i),q)for i,q in enumerate(P)if q and i not in omit]
 seq=[('1',B),*v]
 if n==2:seq.extend((a+'*'+b,x&y)for (a,x),(b,y)in combinations(v,2))
 v={}
 def red(x,w):
  while x and x.bit_length() in v:
   y,b=v[x.bit_length()];x^=y;w^=b
  return x,w
 for j,(_,x)in enumerate(seq):
  x,w=red(x,1<<j)
  if x:v[x.bit_length()]=x,w
 x,w=red(target,0)
 return [s for i,(s,_) in enumerate(seq)if w>>i&1] if not x else None
for k,P in D.items():
 for omit in [(25,),(31,),(25,31)]:
  print(k,omit,{s:fit(P,omit,v,2)for s,v in T.items()},flush=True)
print('F=q25',F if False else T['F']==T['q25'])
