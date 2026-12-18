import sys, time, json
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools'); sys.path.insert(0,'.')
import invsim as S
from alg import Alg
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
a,b,c,e,m=u(Qa[18]),u(Qa[7]),u(Qa[15]),u(Qa[1]),u(Qa[14])
f=(u(Qb[24])^u(Qa[24])).astype(np.uint8)
ENTRY={18,7,15,1,14,21,27}
WQ=[q for q in range(36) if q not in ENTRY and u(Qa[q]).any()]
# is f affine over all 36 wires?  (0 ANDs -> piece would be free)
pl=[np.ones(S.W,dtype=np.uint64)*S.ALL]+[Qa[q].copy() for q in range(36)]
piv=[]
def add(r):
    rr=r.copy()
    for p,bv in piv:
        if (int(rr[p//64])>>(p%64))&1: rr^=bv
    nz=np.flatnonzero(rr)
    if len(nz)==0: return None
    w0=int(nz[0]); val=int(rr[w0]); h=w0*64+((val&-val).bit_length()-1)
    piv.append((h,rr)); return h
for r in pl: add(r)
test=(Qb[24]^Qa[24]).copy()
for p,bv in piv:
    if (int(test[p//64])>>(p%64))&1: test^=bv
print('f is affine over all 36 wires (would make the piece FREE):', not np.flatnonzero(test).size)
print('rank of Aff(wires) =',len(piv))

print('\ndegree filter: exact min degree of f over {a,b,c,e,m,w} for every other wire w')
surv=[]
t0=time.time()
for q in WQ:
    A=Alg([a,b,c,e,m,u(Qa[q])],f,['a','b','c','e','m','w%d'%q])
    md=A.mindeg()
    if md is not None and md<=3: surv.append(('q%d'%q,q,md))
    print('  w=q%-2d care=%2d/64 mindeg=%s %s'%(q,len(A.care),md,'  <== passes filter' if md<=3 else ''))
print('survivors (mindeg<=3):',surv,'  %.0fs'%(time.time()-t0))
json.dump(dict(surv=[[s[0],s[1],s[2]] for s in surv]),open('scan1.json','w'))
