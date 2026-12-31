"""Rotate each augmented group [W; H2_I] without changing its Gram matrix."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize

def objective(x):
    return float(.25*np.sum(abs(x).sum(axis=0)**2))

def lower(x):
    return float(.25*np.sum(abs(x@x.T)))

def rotate(x):
    n=x.shape[1]
    eye=np.eye(n)
    p,q=np.triu_indices(n,1)
    best=x.copy()
    current=eye.copy()
    chosen=current.copy()
    stages=[]
    for eps,budget in zip((1.e-3,1.e-4,1.e-5,1.e-6,1.e-7,1.e-8,1.e-9),
                          (180,240,400,500,550,650,650)):
        base=x@current
        def cayley(y):
            M=eye.copy()
            M[p,q]=-y
            M[q,p]=y
            return np.linalg.inv(M)
        def fun(y):
            H=cayley(y)
            T=base@(2*H-eye)
            V=np.sqrt(T*T+eps**2)
            a=V.sum(axis=0)
            g=(base@H).T@((T/V)*a)@H.T
            return .25*(a@a),g[p,q]-g[q,p]
        y0=np.zeros(len(p))
        if eps==1.e-3:
            direction=np.sin(p+q*13.)*.01
            h=1.e-6
            numeric=(fun(h*direction)[0]-fun(-h*direction)[0])/(2*h)
            assert abs(numeric-fun(y0)[1]@direction)<2.e-6
        r=minimize(fun,y0,method='L-BFGS-B',jac=True,
                   options=dict(maxiter=budget,ftol=1.e-15,gtol=1.e-10,maxcor=15))
        current=current@(2*cayley(r.x)-eye)
        v=x@current
        stages.append([eps,int(r.nit),objective(v)])
        if objective(v)<objective(best):
            best=v
            chosen=current.copy()
    assert np.max(abs(chosen@chosen.T-eye))<1.e-12
    assert np.max(abs(best@best.T-x@x.T))<1.e-12
    return best,chosen,stages

def run(path,out):
    data=dict(np.load(path))
    X=np.concatenate((data['W'],data['H2_I'][:,None]),axis=1)
    tables=[]
    rotations=[]
    changed=[]
    for i,x in enumerate(X):
        b,q,steps=rotate(x)
        tables.append(dict(group=i,original=objective(x),floor=lower(x),new=objective(b),
                           max_gram_change=float(np.max(abs(x@x.T-b@b.T))),steps=steps))
        print(i,objective(x),lower(x),objective(b),flush=True)
        rotations.append(q)
        changed.append(b)
    data['W']=np.ascontiguousarray(np.array(changed)[:,:-1])
    data['H2_I']=np.ascontiguousarray(np.array(changed)[:,-1])
    np.savez_compressed(out/'submission.npz',**data)
    np.save(out/'Q.npy',np.array(rotations))
    stats=dict(source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),groups=tables)
    for k in ('original','floor','new'):
        stats[k]=sum(t[k] for t in tables)
    print(stats['original'],stats['floor'],stats['new'])
    (out/'optimization.json').write_text(json.dumps(stats,indent=2)+'\n')

if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]))
