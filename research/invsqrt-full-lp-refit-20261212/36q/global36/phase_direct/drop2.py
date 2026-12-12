import sys, numpy as np
from scipy.optimize import linprog
D=np.load('ext_base.npz'); A=D['A']; err0=D['err'].astype(float); tol=D['tol'].astype(float); ang=D['ang'].astype(float); F=D['F']
def run(js,fs):
    keep=[c for c in range(33) if c not in js]
    err=err0-sum(ang[j]*A[:,j].astype(float) for j in js)
    B=np.stack([A[:,c] for c in keep]+[F[:,f] for f in fs],1).astype(np.float32); k=B.shape[1]
    m0=tol-np.abs(err); rows=np.argpartition(m0,3000)[:3000]; S=1e7
    for it in range(60):
        Ar=B[rows].astype(float); e=err[rows]; t=tol[rows]
        Aub=np.r_[np.c_[Ar,np.ones(len(rows))],np.c_[-Ar,np.ones(len(rows))]]
        r=linprog(np.r_[np.zeros(k),-1.0],A_ub=Aub/S,b_ub=np.r_[t-e,t+e]/S,bounds=[(-2**52,2**52)]*k+[(None,None)],method='highs')
        d=r.x[:k]; m=r.x[k]
        if m<0: return m
        full=np.empty(len(err))
        for s in range(0,len(err),200000):
            full[s:s+200000]=tol[s:s+200000]-np.abs(err[s:s+200000]+B[s:s+200000].astype(float)@d)
        bad=np.flatnonzero(full<m-1)
        if len(bad)==0: return full.min()
        rows=np.unique(np.r_[rows,bad[np.argsort(full[bad])[:3000]]])
for js in [(16,27),(16,10),(16,0),(16,11),(16,17),(16,28)]:
    print(js,'+q25@6500 ->',run(js,[24]),flush=True)
