import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
from cubic import *
import numpy as np
T=int(sys.argv[1]); tgt=int(sys.argv[2])
xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs); NB=(NS+7)//8; ONES=(1<<NS)-1
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes(NB,'little'),dtype=np.uint8),bitorder='little')[:NS]
q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if n==T: break
    if cond is not None or op in("PUSH_CONDITION","POP_CONDITION","BIT_INVERT","Z","CZ","CCZ","NEG","Z_POW"): continue
    if op=="HMR": q[idx[0]]=0
    elif op=="CX": q[idx[1]]^=q[idx[0]]
    elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]
    elif op=="X": q[idx[0]]^=ONES
    elif op=="SWAP": a,b=idx; q[a],q[b]=q[b],q[a]
    elif op=="CSWAP": c,a,b=idx; d=(q[a]^q[b])&q[c]; q[a]^=d; q[b]^=d
arr=np.stack([unpack(q[i]) for i in range(36)]).astype(np.uint64)
y=arr[tgt]
def determines(ws):
    key=np.zeros(NS,dtype=np.uint64)
    for i in ws: key|=arr[i]<<np.uint64(i)
    o=np.lexsort((y,key)); ks=key[o]; vs=y[o]
    return not np.any((ks[1:]==ks[:-1])&(vs[1:]!=vs[:-1]))
ws=[i for i in range(36) if i!=tgt and arr[i].any() and not arr[i].all()]
print("all others determine:",determines(ws))
sys.exit(0)
changed=True
while changed:
    changed=False
    for i in list(ws):
        t=[j for j in ws if j!=i]
        if determines(t): ws=t; changed=True
print("minimal set",ws,len(ws))
np.save(f"dep_{T}_{tgt}.npy",np.stack([arr[i] for i in ws+[tgt]]))
# count distinct patterns on ws
key=np.zeros(NS,dtype=np.uint64)
for k,i in enumerate(ws): key|=arr[i]<<np.uint64(k)
print("distinct input patterns",len(np.unique(key)))
