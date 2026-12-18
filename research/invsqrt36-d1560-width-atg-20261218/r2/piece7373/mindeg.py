import json, itertools
import numpy as np
J=json.load(open('care.json')); care=J['care']; fv=np.array(J['f'],dtype=np.uint8); miss=J['miss']
care=np.array(care); n=len(care)
def mono(mask, pts):
    v=np.ones(len(pts),dtype=np.uint8)
    for k in range(5):
        if (mask>>k)&1: v = v & ((pts>>k)&1).astype(np.uint8)
    return v
fc=fv[care]

# --- independent GF(2) solve:  does M z = f|care have a solution with deg<=3 monomials? ---
masks3=[mk for mk in range(32) if bin(mk).count('1')<=3]
M=np.array([mono(mk,care) for mk in masks3],dtype=np.uint8).T   # n x 26
def gf2_solve(A,b):
    A=A.copy().astype(np.uint8); b=b.copy().astype(np.uint8)
    rows,cols=A.shape; piv=[]; r=0
    for cidx in range(cols):
        pr=None
        for i in range(r,rows):
            if A[i,cidx]: pr=i;break
        if pr is None: continue
        A[[r,pr]]=A[[pr,r]]; b[[r,pr]]=b[[pr,r]]
        for i in range(rows):
            if i!=r and A[i,cidx]:
                A[i]^=A[r]; b[i]^=b[r]
        piv.append(cidx); r+=1
        if r==rows: break
    # inconsistency?
    for i in range(r,rows):
        if not A[i].any() and b[i]: return None,r
    return piv,r
sol,rk=gf2_solve(M,fc)
print('deg<=3 system: rank=%d  solvable=%s'%(rk, sol is not None))

# --- explicit certificate: lambda in GF(2)^32 supported on care, annihilating all deg<=3 monomials, <lambda,f>=1 ---
allpts=np.arange(32)
rowsA=[mono(mk,allpts) for mk in masks3]                 # 26 constraints  <lam, mono>=0
for p in miss: 
    ind=np.zeros(32,dtype=np.uint8); ind[p]=1; rowsA.append(ind)   # lam_p = 0
A=np.array(rowsA,dtype=np.uint8)                          # 29 x 32
# nullspace of A  (lambda vectors)
Ar=A.copy(); rows,cols=Ar.shape; piv=[]; r=0
for cidx in range(cols):
    pr=None
    for i in range(r,rows):
        if Ar[i,cidx]: pr=i;break
    if pr is None: continue
    Ar[[r,pr]]=Ar[[pr,r]]
    for i in range(rows):
        if i!=r and Ar[i,cidx]: Ar[i]^=Ar[r]
    piv.append(cidx); r+=1
free=[c for c in range(cols) if c not in piv]
print('annihilator dimension =',len(free))
lams=[]
for fc_ in free:
    lam=np.zeros(cols,dtype=np.uint8); lam[fc_]=1
    for i,pc in enumerate(piv): lam[pc]=Ar[i,fc_]
    assert not (A.dot(lam)%2).any(), 'lambda fails constraints'
    lams.append(lam)
for lam in lams:
    sup=[int(t) for t in np.flatnonzero(lam)]
    pair=int(np.dot(lam,fv)%2)
    print('  lambda support(size %d)=%s   <lambda,f> = %d'%(len(sup),sup,pair))
good=[lam for lam in lams if int(np.dot(lam,fv)%2)==1]
print('CERTIFICATE EXISTS (deg<=3 impossible):', len(good)>0)
if good:
    lam=good[0]; sup=[int(t) for t in np.flatnonzero(lam)]
    print('  certificate lambda: sum of f over tuples', sup, '= 1, while every monomial of degree<=3 sums to 0 there')
    # double check by brute force over all 26 deg<=3 monomials
    chk=[int(np.dot(lam,mono(mk,allpts))%2) for mk in masks3]
    print('  all deg<=3 monomial pairings zero:', not any(chk))
    for mk in range(32):
        if bin(mk).count('1')==4:
            print('   deg-4 monomial mask',mk,'pairing',int(np.dot(lam,mono(mk,allpts))%2))
