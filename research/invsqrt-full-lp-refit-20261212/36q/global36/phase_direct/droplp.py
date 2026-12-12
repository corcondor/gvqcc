# 回転を1本抜いて（必要なら中間値の回転を1本足して）、残りの角度を全入力で付け直したときの最小余裕（切除平面法）
import sys, numpy as np
from scipy.optimize import linprog
D=np.load('ext_base.npz'); A=D['A']; err0=D['err'].astype(float); tol=D['tol'].astype(float); ang=D['ang'].astype(float)
F=D['F']
def run(j,f=None,quiet=True):
    keep=[c for c in range(33) if c!=j]
    err=err0-ang[j]*A[:,j].astype(float)
    cols=[A[:,c] for c in keep]+([F[:,f]] if f is not None else [])
    B=np.stack(cols,1).astype(np.float32); k=B.shape[1]
    m0=tol-np.abs(err); rows=np.argpartition(m0,3000)[:3000]; S=1e7
    for it in range(60):
        Ar=B[rows].astype(float); e=err[rows]; t=tol[rows]
        Aub=np.r_[np.c_[Ar,np.ones(len(rows))],np.c_[-Ar,np.ones(len(rows))]]
        r=linprog(np.r_[np.zeros(k),-1.0],A_ub=Aub/S,b_ub=np.r_[t-e,t+e]/S,bounds=[(-2**52,2**52)]*k+[(None,None)],method='highs')
        if r.x is None: return None
        d=r.x[:k]; m=r.x[k]
        if m<0: return m
        full=np.empty(len(err))
        for s in range(0,len(err),200000):
            full[s:s+200000]=tol[s:s+200000]-np.abs(err[s:s+200000]+B[s:s+200000].astype(float)@d)
        bad=np.flatnonzero(full<m-1)
        if not quiet: print(' ',it,m,full.min(),len(bad),flush=True)
        if len(bad)==0: return full.min()
        rows=np.unique(np.r_[rows,bad[np.argsort(full[bad])[:3000]]])
    return ('nc',m,full.min())
print('tol min',tol.min(),'base margin',(tol-np.abs(err0)).min(),flush=True)
order=np.argsort(np.abs(ang))
for j in order:
    print('drop',j,'ang',ang[j],'->',run(j),flush=True)
