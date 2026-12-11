"""Reweighted hinge minimization with active-row insertion.
All real-valued margins are in units of 1e-12 turns. Derived from #685."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import scipy.sparse as sp
import json,sys
from multiprocessing import Pool
D=np.load('basis.npz')
A=D['A']
k=[i for i in range(33) if i not in (16,27)]+[27]
B=np.ascontiguousarray(A[:,k],dtype=np.float32)
t=D['tol']
r=D['err'].copy()
for i in [16,27]:
    r-=A[:,i]*D['w'][i]*1.e12
start=np.array(json.load(open('upstream/winr.json'))['weights'])
def gapfull(h):
    return t-abs(r+B@h.astype('f'))
init=np.argpartition(gapfull(start),900)[:900]
def search(job):
    m,seed=job
    rg=np.random.default_rng(seed)
    beta=rg.uniform(.8,2.0)
    jitter=rg.uniform(.08,.85) if seed else 0.
    focus=10**rg.uniform(-4,-.2)
    I=init
    base=None
    best=None
    h=start.copy()
    for it in range(12):
        x=B[I].astype(float)
        n=len(x)
        b=x[:,-1]
        G=sp.hstack((sp.vstack([sp.csc_matrix(x),sp.csc_matrix(-x)]),
                     -sp.vstack([sp.diags(1.-b),sp.diags(b)]))).tocsc()
        rhs=np.r_[t[I]-m-r[I],t[I]-m+r[I]]
        if base is None:
            probs=np.exp(rg.normal(0,jitter,n))
        else:
            a=np.maximum(m-(t[I]-abs(r[I]+x@h)),0)
            probs=1/(a+focus)**beta
            probs=probs/probs.max()
            probs*=np.exp(rg.normal(0,jitter/3,n))
        obj=np.r_[np.zeros(32),probs]
        sol=linprog(obj,G,rhs,bounds=[(-10000,10000)]*31+[(-40,-26)]+[(0,14)]*n,method='highs',options={'threads':1})
        if not sol.success: break
        h=sol.x[:32]; base=True
        z=gapfull(h)
        bad=np.flatnonzero(z<m-.0015)
        new=bad[~np.isin(bad,I)]
        if len(new):
            I=np.unique(np.r_[I,new[np.argsort(z[new])[:150]]])
            if len(new)>600:base=None
            continue
        if len(bad) < 10:continue
        if best is None or len(bad)<best[0]:best=(len(bad),h.copy())
        elif it>4 and len(bad)==best[0]:break
    if not best: return
    return m,seed,best[0],best[1].tolist()

if __name__=='__main__':
    import warnings
    warnings.filterwarnings('ignore')
    margins=[.03,.06,.10,.16,.22,.30,.45,.6,1.05,1.5] if len(sys.argv)==1 else [float(v) for v in sys.argv[1:]]
    jobs=[(m,s) for s in range(18) for m in margins]
    out={}
    with Pool(5) as pool, open('runs/sparse.jsonl','w') as f:
        for res in pool.imap(search,jobs):
            if res:
                m,s,n,h=res
                if n<out.get(m,1000000):
                    out[m]=n
                    print(m,s,n,flush=True)
                print(json.dumps(dict(m=m,seed=s,n=n,h=h)),file=f,flush=True)
