import numpy as np, math
from scipy.optimize import linprog
D=np.load("cap.npz"); A=D["A"].astype(float); err=D["err"].astype(float); tol=D["tol"].astype(float)
R=A.shape[1]
def lp(cols, err=err):
    B=A[:,cols]; k=len(cols); m0=tol-np.abs(err); rows=np.argpartition(m0,3000)[:3000]; S=1e7
    for it in range(80):
        Ar=B[rows]; e=err[rows]; t=tol[rows]
        c=np.r_[np.zeros(k),-1.0]
        Aub=np.r_[np.c_[Ar,np.ones(len(rows))],np.c_[-Ar,np.ones(len(rows))]]
        r=linprog(c,A_ub=Aub/S,b_ub=np.r_[t-e,t+e]/S,bounds=[(-2**62,2**62)]*k+[(None,None)],method="highs")
        if r.status!=0: return None
        d=r.x[:k]; m=r.x[k]
        full=tol-np.abs(err+B@d); bad=np.flatnonzero(full<m-1)
        if len(bad)==0: return m
        rows=np.unique(np.r_[rows,bad[np.argsort(full[bad])[:3000]]])
    return m
def cost(m,n): eps=math.pi*m/2**64/n; return n*(0.56*math.log2(1/eps)+5.3)/4*36
base=cost(58803290,33); print("base rot cost",base)
for j in range(R):
    cols=[c for c in range(R) if c!=j]
    e2=((D["err"].astype(np.int64)-(D["A"][:,j].astype(np.int64)*np.int64(D["ang"][j]))).astype(np.int64)).astype(float); m=lp(cols,e2)
    print(j, D["L"][j], "m", None if m is None else int(m), "" if (m is None or m<=0) else "delta %.1f"%(cost(m,32)-base), flush=True)
