import sys, json, time
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
WQ=[q for q in range(36) if u(Qa[q]).any()]
PL=[Qa[q].copy() for q in WQ]                       # packed planes, 34 wires
n=len(WQ)
fpl=(Qb[24]^Qa[24]).copy()
MON=[()]+[(i,) for i in range(n)]
MON+=[(i,j) for i in range(n) for j in range(i+1,n)]
MON+=[(i,j,k) for i in range(n) for j in range(i+1,n) for k in range(j+1,n)]
print('monomials:',len(MON))
ONE=np.full(S.W,S.ALL,dtype=np.uint64)
def mplane(t):
    r=ONE.copy()
    for i in t: r&=PL[i]
    return r
def tobits(pl, sel):
    return S.unpack(pl)[sel]
rng=np.random.default_rng(7)
sel=rng.choice(S.NX,size=8192,replace=False)
with heavy('p7373-deg3solve'):
  for it in range(12):
    N=len(sel)
    cols=[]
    for t in MON:
        v=tobits(mplane(t),sel)
        cols.append(int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little'))
    fv=tobits(fpl,sel)
    y0=int.from_bytes(np.packbits(fv,bitorder='little').tobytes(),'little')
    t0=time.time(); piv={}
    for i,cv in enumerate(cols):
        x=cv; pv=1<<i
        while x:
            h=x.bit_length()-1
            if h in piv: x^=piv[h][0]; pv^=piv[h][1]
            else: piv[h]=(x,pv); break
    y=y0; pf=0
    while y:
        h=y.bit_length()-1
        if h in piv: y^=piv[h][0]; pf^=piv[h][1]
        else: break
    if y!=0:
        print('iter %d: N=%d rank=%d  INCONSISTENT -> no degree<=3 polynomial in the 36 wires fits f.  (%.0fs)'%(it,N,len(piv),time.time()-t0))
        json.dump(dict(result='no_deg3',N=N,rank=len(piv)),open('deg3_result.json','w'))
        break
    terms=[i for i in range(len(MON)) if (pf>>i)&1]
    acc=np.zeros(S.W,dtype=np.uint64)
    for i in terms: acc^=mplane(MON[i])
    diff=S.unpack(acc^fpl)
    nd=int(diff.sum())
    print('iter %d: N=%d rank=%d  solved with %d terms -> mismatches on all %d inputs: %d   (%.0fs)'%(it,N,len(piv),len(terms),S.NX,nd,time.time()-t0))
    if nd==0:
        print('GLOBAL degree<=3 representation FOUND, %d terms'%len(terms))
        json.dump(dict(result='deg3_exists',terms=[list(MON[i]) for i in terms],wires=WQ),open('deg3_result.json','w'))
        np.save('deg3_terms.npy',np.array(terms))
        break
    bad=np.flatnonzero(diff)
    add=bad if len(bad)<=4096 else rng.choice(bad,size=4096,replace=False)
    sel=np.unique(np.concatenate([sel,add]))
