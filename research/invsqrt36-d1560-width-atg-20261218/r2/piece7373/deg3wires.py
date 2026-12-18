import sys, json, time, itertools
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
WQ=[q for q in range(36) if u(Qa[q]).any()]          # 34 nonzero wires (q21,q27 identically zero)
print('wire variables used:',len(WQ),WQ)
f_all=(u(Qb[24])^u(Qa[24])).astype(np.uint8)
rng=np.random.default_rng(20261218)
for N in (8192, 10240):
    sel=rng.choice(S.NX, size=N, replace=False)
    Wv=np.stack([u(Qa[q])[sel].astype(np.uint8) for q in WQ])    # 34 x N
    fs=f_all[sel]
    n=len(WQ)
    def toint(v):
        return int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little')
    cols=[]; names=[]
    cols.append(toint(np.ones(N,dtype=np.uint8))); names.append('1')
    for i in range(n):
        cols.append(toint(Wv[i])); names.append('q%d'%WQ[i])
    for i in range(n):
        for j in range(i+1,n):
            cols.append(toint(Wv[i]&Wv[j])); names.append('q%d*q%d'%(WQ[i],WQ[j]))
    for i in range(n):
        for j in range(i+1,n):
            wij=Wv[i]&Wv[j]
            for k in range(j+1,n):
                cols.append(toint(wij&Wv[k])); names.append('q%d*q%d*q%d'%(WQ[i],WQ[j],WQ[k]))
    print('N=%d  monomials of degree<=3 : %d'%(N,len(cols)))
    t0=time.time(); piv={}
    for cv in cols:
        x=cv
        while x:
            h=x.bit_length()-1
            if h in piv: x^=piv[h]
            else: piv[h]=x; break
    rank=len(piv)
    y=toint(fs)
    while y:
        h=y.bit_length()-1
        if h in piv: y^=piv[h]
        else: break
    rep = (y==0)
    print('  rank of monomial span on the sample = %d   f representable by a degree<=3 polynomial in the 36 wires: %s   (%.0fs)'%(rank,rep,time.time()-t0))
    print('  codimension of the span inside GF(2)^%d = %d  -> a false PASS would need f to fall in a 2^-%d event'%(N,N-rank,N-rank))
    if not rep:
        print('  ==> PROOF: no degree<=3 polynomial in ANY affine forms over the 36 wires agrees with f on the reachable set.')
        break
