import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
from cubic import *
import numpy as np, collections
xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs); NB=(NS+7)//8
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes(NB,'little'),dtype=np.uint8),bitorder='little')[:NS]
q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
T=9000
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if n==T: break
    if cond is not None or op in("PUSH_CONDITION","POP_CONDITION","BIT_INVERT","Z","CZ","CCZ","NEG","Z_POW"): continue
    if op=="HMR": q[idx[0]]=0
    elif op=="CX": q[idx[1]]^=q[idx[0]]
    elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]
    elif op=="X": q[idx[0]]^=(1<<NS)-1
    elif op=="SWAP": a,b=idx; q[a],q[b]=q[b],q[a]
    elif op=="CSWAP": c,a,b=idx; d=(q[a]^q[b])&q[c]; q[a]^=d; q[b]^=d
a,b,c=[unpack(q[i]).astype(int) for i in (13,17,28)]
print(collections.Counter(zip(a,b,c)))
