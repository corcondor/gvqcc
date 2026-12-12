# 既存の回転1本を中間値の回転1本に入れ替える総当たり（余裕の小さい3万入力）
import numpy as np
from scipy.optimize import linprog
D=np.load('ext_base.npz'); A=D['A']; F=D['F']; err=D['err'].astype(float); tol=D['tol'].astype(float)
m0=tol-np.abs(err); R=np.argpartition(m0,30000)[:30000]
M=np.concatenate([A[R],F[R]],1).astype(float); e=err[R]; t=tol[R]; S=1e7
def lp(cs):
    B=M[:,cs]; k=B.shape[1]; n=len(e)
    Aub=np.r_[np.c_[B,np.ones(n)],np.c_[-B,np.ones(n)]]
    r=linprog(np.r_[np.zeros(k),-1.0],A_ub=Aub/S,b_ub=np.r_[t-e,t+e]/S,bounds=[(-2**44,2**44)]*k+[(None,None)],method='highs')
    return r.x[k] if r.x is not None else -1e30
base=lp(list(range(33)))
res=np.load('add1.npy'); top=[int(f) for m,f in res[:12]]
best=[]
for f in top:
    for j in range(33):
        cs=[c for c in range(33) if c!=j]+[33+f]
        m=lp(cs); best.append((m/base,j,f))
    best.sort(reverse=True); print('f',f,'best so far',best[:3],flush=True)
