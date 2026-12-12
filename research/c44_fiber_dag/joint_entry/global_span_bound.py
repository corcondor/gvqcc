"""Lower bound E2 for arbitrary real, unlimited-rank coefficients in all nine groups."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from scipy.sparse.linalg import LinearOperator,cg
from donor_screen import packed

def bound(parent,reference,out,iterations):
    z=np.load(parent);F=np.load(reference)['F'];W=z['W'];ng,b,c=W.shape
    D=packed(z['angle_words'][76:],z['tree_edges']).reshape(len(F),ng,b).transpose(1,0,2)
    qr=[la.qr(d,mode='economic') for d in D]
    Q=np.stack([a for a,_ in qr]);flat=np.concatenate(list(Q),axis=1)
    K=flat.T@flat
    mineig=float(la.eigvalsh(K,subset_by_index=[0,0])[0])
    cross=K.reshape(ng,b,ng,b).transpose(0,2,1,3).copy()
    target=Q.transpose(0,2,1)@(F@Q)
    def gram(x):
        a=x.reshape(ng,b,b)
        return np.sum((cross@a[None,:,:,:])@cross.transpose(0,1,3,2),axis=1).ravel()
    system=LinearOperator((target.size,target.size),matvec=gram,dtype=float)
    X=np.array([r@v for (_,r),v in zip(qr,W)])
    start=(X@X.transpose(0,2,1)).ravel()
    it=0
    def count(_):
        nonlocal it
        it+=1
    solution,info=cg(system,target.ravel(),x0=start,rtol=1e-13,maxiter=iterations,callback=count)
    a=solution.reshape(ng,b,b);fit=sum(q@h@q.T for q,h in zip(Q,a))
    E=F-fit
    e=la.norm(E);adj=la.norm(Q.transpose(0,2,1)@(E@Q))
    lower=1000*np.sqrt(max(0,e**2-(adj/mineig)**2))
    res=dict(iterations=it,precision_target_met=info==0,groups=ng,rows=b,min_gram_eigenvalue=mineig,
             attainable_linear_residual_mha=1000*e,adjoint_residual_fro=adj,lower_bound_mha=lower)
    out.write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('reference',type=Path);p.add_argument('out',type=Path);p.add_argument('--iterations',type=int,default=500)
    a=p.parse_args();bound(a.parent,a.reference,a.out,a.iterations)
