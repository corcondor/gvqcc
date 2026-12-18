import sys, json, time, itertools
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
a,b,c,e,m=u(Qa[18]),u(Qa[7]),u(Qa[15]),u(Qa[1]),u(Qa[14])
idx=(a.astype(np.uint32))|(b.astype(np.uint32)<<1)|(c.astype(np.uint32)<<2)|(e.astype(np.uint32)<<3)|(m.astype(np.uint32)<<4)
f=(u(Qb[24])^u(Qa[24])).astype(np.uint8)
# 36-bit state per input
with heavy('p7373-fibers'):
    ST=np.zeros(S.NX,dtype=np.uint64)
    for q in range(36):
        ST |= (u(Qa[q]).astype(np.uint64) << np.uint64(q))
def rank_of(vs):
    piv=[]; r=0
    for v in vs:
        x=int(v)
        for p in piv:
            if x>>(p.bit_length()-1)&1: x^=p
        # proper reduce
        x=int(v)
        for p in piv:
            h=p.bit_length()-1
            if (x>>h)&1: x^=p
        if x: piv.append(x); piv.sort(key=lambda z:-z.bit_length())
    return piv
def span_add(piv, v):
    x=int(v)
    for p in piv:
        h=p.bit_length()-1
        if (x>>h)&1: x^=p
    if x:
        piv.append(x); piv.sort(key=lambda z:-z.bit_length())
        return True
    return False
order=np.argsort(idx,kind='stable')
ST_s=ST[order]; idx_s=idx[order]
bounds=np.searchsorted(idx_s, np.arange(33))
care=[t for t in range(32) if bounds[t+1]>bounds[t]]
DT={}
print('per-fiber difference-space ranks:')
for t in care:
    seg=ST_s[bounds[t]:bounds[t+1]]
    base=seg[0]
    d=seg[1:]^base
    piv=[]
    for v in d:
        span_add(piv,v)
        if len(piv)>=36: break
    DT[t]=piv
    print('  t=%2d n=%8d  dim Delta_t = %2d'%(t,len(seg),len(piv)))
# union over all care fibers
allp=[]
for t in care:
    for v in DT[t]: span_add(allp,v)
print('rank of sum of Delta_t over all 29 care fibers =',len(allp),'  -> dim of entry-determined affine forms = %d (incl. constant)'%(36-len(allp)+1))
np.save('ST.npy',ST); json.dump({str(t):[int(v) for v in DT[t]] for t in care}, open('DT.json','w'))
# which affine forms are entry-determined everywhere?  solve c _|_ allp
A=np.zeros((len(allp),36),dtype=np.uint8)
for i,v in enumerate(allp):
    for k in range(36): A[i,k]=(int(v)>>k)&1
# nullspace
Ar=A.copy(); rows,cols=Ar.shape; piv=[]; r=0
for ci in range(cols):
    pr=None
    for i in range(r,rows):
        if Ar[i,ci]: pr=i; break
    if pr is None: continue
    Ar[[r,pr]]=Ar[[pr,r]]
    for i in range(rows):
        if i!=r and Ar[i,ci]: Ar[i]^=Ar[r]
    piv.append(ci); r+=1
free=[ci for ci in range(cols) if ci not in piv]
print('nullspace dim (entry-determined wire-linear forms, excl constant) =',len(free))
for fc in free:
    lam=np.zeros(cols,dtype=np.uint8); lam[fc]=1
    for i,pc in enumerate(piv): lam[pc]=Ar[i,fc]
    sup=[int(k) for k in np.flatnonzero(lam)]
    print('   basis vector: XOR of wires',['q%d'%k for k in sup])
