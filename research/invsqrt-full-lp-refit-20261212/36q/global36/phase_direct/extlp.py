# 既存33回転の角度調整＋任意の特徴量（新しい回転）で、全入力の最小余裕を最大化する（切除平面法）
import sys, numpy as np
from scipy.optimize import linprog
D=np.load(sys.argv[1]); mode=sys.argv[2] if len(sys.argv)>2 else 'all'
A=D['A']; F=D['F']; err=D['err'].astype(float); tol=D['tol'].astype(float)
B=A if mode=='base' else np.concatenate([A,F],1)
k=B.shape[1]; print('cols',k,flush=True)
m0=tol-np.abs(err); rows=np.argpartition(m0,3000)[:3000]
S=1e7
for it in range(80):
    Ar=B[rows].astype(float); e=err[rows]; t=tol[rows]
    c=np.r_[np.zeros(k),-1.0]
    Aub=np.r_[np.c_[Ar,np.ones(len(rows))],np.c_[-Ar,np.ones(len(rows))]]
    bub=np.r_[t-e,t+e]
    r=linprog(c,A_ub=Aub/S,b_ub=bub/S,bounds=[(-2**44,2**44)]*k+[(None,None)],method='highs')
    if r.x is None: print(r.message); sys.exit()
    d=r.x[:k]; m=r.x[k]
    full=np.empty(len(err))
    for s in range(0,len(err),200000):
        full[s:s+200000]=tol[s:s+200000]-np.abs(err[s:s+200000]+B[s:s+200000].astype(float)@d)
    bad=np.flatnonzero(full<m-1)
    print(it,'lp m %.4g true min %.4g viol %d'%(m,full.min(),len(bad)),flush=True)
    if len(bad)==0: break
    rows=np.unique(np.r_[rows,bad[np.argsort(full[bad])[:3000]]])
rel=(full/tol); print('min margin',full.min(),'gain x',full.min()/m0.min(),'min rel margin',rel.min())
used=np.flatnonzero(np.abs(d[A.shape[1]:])>1e3) if mode!='base' else []
print('new features used',len(used))
np.save('extd_%s.npy'%mode,d)
