"""LP dual-guided temporal feature proposals, not a circuit-equivalence proof."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from audit import capture,replay

def search(parent,receipt):
    x,ops,A,idx,weights,err,tol,margin=capture(parent)
    scale=1e7;n=len(A)
    prec=[j for j,i in enumerate(idx) if ops[i][0]==19 and ops[i][4]%(1<<125)!=0]
    small=sorted(prec,key=lambda j:abs(int(weights[j])))[:5]
    R=json.loads(Path(receipt).read_text())
    I=np.unique(np.r_[np.arange(0,n,1700),np.argsort(margin)[:1000],np.array(R['first_bad'])-1,np.arange(1,1024)-1])
    xx=x[I];mask=(1<<len(I))-1;t=tol[I]/scale
    pool={};depth=0
    def hook(i,q,a):
        nonlocal depth
        if depth==0:
            for k,v in enumerate(q):
                if v and v!=mask and v not in pool:pool[v]=(i,k)
        if ops[i][0]==129:depth+=1
        elif ops[i][0]==1:depth-=1
    replay(ops,xx,hook)
    loc=list(pool.values())
    Z=np.stack([np.unpackbits(np.frombuffer(v.to_bytes((len(I)+7)//8,'little'),np.uint8),bitorder='little')[:len(I)] for v in pool]).astype(np.float32)
    del pool
    def fit(F,b):
        m=F.shape[1]
        C=np.c_[np.r_[F,-F],np.ones(2*len(b))]
        return linprog(np.r_[np.zeros(m),-1],A_ub=C,b_ub=np.r_[t-b,t+b],bounds=[(-1e6,1e6)]*m+[(None,None)],method='highs')
    results=[]
    for jj in small[1:]:
        drop=[small[0],jj];keep=[j for j in prec if j not in drop];b=err[I].astype(float)/scale
        for j in drop:b-=A[I,j]*(int(weights[j])/scale)
        F=A[I][:,keep].astype(float);r=fit(F,b);assert r.success
        dual=r.ineqlin.marginals[:len(I)]-r.ineqlin.marginals[len(I):]
        scores=np.abs(Z@dual.astype(np.float32))
        top=np.argsort(scores)[-16:][::-1]
        candidates=[]
        for k in top:
            for inv in (0,1):
                z=fit(np.column_stack([F,Z[k] if not inv else 1-Z[k]]),b)
                if z.success:candidates.append(dict(loc=loc[k],inv=inv,margin=float(z.x[-1])))
        candidates.sort(key=lambda z:z['margin'],reverse=True)
        results.append(dict(drop=[int(idx[j]) for j in drop],base_margin=float(r.x[-1]),best=candidates[:5]))
    return dict(sample=len(I),pool=len(loc),scale=scale,results=results)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent');p.add_argument('--receipt',default='candidate_receipt.json');a=p.parse_args()
    print(json.dumps(search(a.parent,a.receipt),indent=2))
