"""Rank-preserving, simultaneous orthogonal factor rotations for L1 normalization."""
import argparse,json
from pathlib import Path
import numpy as np,scipy.linalg as la
from scipy.optimize import minimize
def improve(X):
    r=X.shape[1];i,j=np.triu_indices(r,1);eye=np.eye(r);rot=eye.copy()
    f=lambda x:.25*np.sum(np.square(np.sum(np.abs(x),axis=0)))
    base=f(X);history=[]
    for eps,itmax in [(1e-3,70),(2e-4,100),(4e-5,140),(8e-6,120),(1.5e-6,100),(0.,55)]:
        current=X@rot
        def objective(t,return_rot=False):
            a=np.zeros((r,r));a[i,j]=t;a[j,i]=-t
            inv=la.solve(eye-a,eye,check_finite=False);q=2*inv-eye
            if return_rot:return q
            y=current@q
            if eps:
                s=np.sqrt(y*y+eps**2);dy=y/s
            else:s=np.abs(y);dy=np.sign(y)
            l=np.sum(s,axis=0);gq=current.T@(dy*(.5*l));ga=2*inv.T@gq@inv.T
            return .25*l@l,(ga[i,j]-ga[j,i])
        opt=minimize(objective,np.zeros(len(i)),jac=True,method='L-BFGS-B',options={'ftol':1e-13,'gtol':1e-8,'maxiter':itmax,'maxls':30})
        trial=rot@objective(opt.x,True);err=f(X@trial)
        if err<f(X@rot):rot=trial
        history.append((eps,opt.nit,err))
    return rot,history
def run(src,dst):
    z=dict(np.load(src));w=z['W'];h=z['H2_I'];a=np.concatenate([w,h[:,None]],axis=1)
    log=[];orig=a.copy()
    for g,x in enumerate(a):
        q,hist=improve(x);log.append((g,hist));a[g]=x@q
        print(g,hist[-1],float(la.norm(a[g]@a[g].T-orig[g]@orig[g].T)),flush=True)
    out=Path(dst);out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/'submission.npz',**dict(z,W=a[:,:-1],H2_I=a[:,-1]))
    (out/'gauge_history.json').write_text(json.dumps(log,indent=2))
if __name__=='__main__':
    import sys;run(*sys.argv[1:])
