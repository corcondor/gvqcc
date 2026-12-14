# 33本の回転を、既存33本＋中間値524個の中から選び直す（本数は増やさない）。余裕の小さい3万入力で後退消去
import numpy as np
from scipy.optimize import linprog
D=np.load('ext_base.npz'); A=D['A']; F=D['F']; err=D['err'].astype(float); tol=D['tol'].astype(float)
m0=tol-np.abs(err); R=np.argpartition(m0,30000)[:30000]
M=np.concatenate([A[R],F[R]],1).astype(float); e=err[R]; t=tol[R]; S=1e7
# 重複列を除く
_,ui=np.unique(M,axis=1,return_index=True); cols=sorted(ui)
def lp(cs):
    B=M[:,cs]; k=B.shape[1]; n=len(e)
    Aub=np.r_[np.c_[B,np.ones(n)],np.c_[-B,np.ones(n)]]
    r=linprog(np.r_[np.zeros(k),-1.0],A_ub=Aub/S,b_ub=np.r_[t-e,t+e]/S,bounds=[(-2**44,2**44)]*k+[(None,None)],method='highs')
    return (r.x[k],r.x[:k]) if r.x is not None else (-1e30,None)
base=lp(list(range(33)))[0]; print('base',base,'distinct cols',len(cols),flush=True)
cur=list(cols); m,x=lp(cur); print('all',len(cur),m/base,flush=True)
while len(cur)>33:
    # 寄与の小さい列から一度に複数落とす（多いうちは速く）
    nd=max(1,(len(cur)-33)//8)
    sc=np.abs(x)*M[:,cur].std(0)
    drop=set(np.argsort(sc)[:nd]); cur=[c for i,c in enumerate(cur) if i not in drop]
    m,x=lp(cur); print(len(cur),round(m/base,4),flush=True)
print('final',sorted(cur),[('A' if c<33 else tuple(D['meta'][c-33])) for c in cur])
np.save('swap_cols.npy',np.array(cur))
