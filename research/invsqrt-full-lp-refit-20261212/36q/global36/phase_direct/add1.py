# 既存33回転＋新しい回転1本：どの中間値に回転を足すと最小余裕が一番増えるかを、余裕の小さい入力で選別
import numpy as np, sys
from scipy.optimize import linprog
D=np.load('ext_base.npz'); A=D['A']; F=D['F']; err=D['err'].astype(float); tol=D['tol'].astype(float)
m0=tol-np.abs(err); R=np.argpartition(m0,30000)[:30000]
S=1e7
def lp(cols_extra):
    B=np.concatenate([A[R],F[R][:,cols_extra]],1).astype(float); k=B.shape[1]; e=err[R]; t=tol[R]
    c=np.r_[np.zeros(k),-1.0]
    Aub=np.r_[np.c_[B,np.ones(len(R))],np.c_[-B,np.ones(len(R))]]
    r=linprog(c,A_ub=Aub/S,b_ub=np.r_[t-e,t+e]/S,bounds=[(-2**44,2**44)]*k+[(None,None)],method='highs')
    return r.x[k] if r.x is not None else -1
base=lp([]); print('base on rows',base,flush=True)
res=[]
for f in range(F.shape[1]):
    res.append((lp([f]),f))
res.sort(reverse=True)
print('top',[(round(m/base,3),f,tuple(D['meta'][f])) for m,f in res[:10]],flush=True)
np.save('add1.npy',np.array(res))
