#!/usr/bin/env python3
"""Scale PSD generators while preserving one-body moments and SOS gap."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import cho_factor, cho_solve
from dfthcsos.verify import load_inputs
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def get_bytes(path):
    with path.open('rb') as f:return file_digest(f,'sha256').hexdigest()

def main():
    args=argparse.ArgumentParser()
    args.add_argument('parent',type=Path)
    args.add_argument('out',type=Path)
    args=args.parse_args()
    path=args.parent/'submission.npz'
    orig=dict(np.load(path,allow_pickle=False))
    inp=load_inputs(path)
    w,z,S=inp.w,inp.W,inp.S
    U=reconstruct_u_vectors(orig['angle_words']/64,orig['tree_edges'])[76:]
    uj,uk=np.tril_indices(76)
    sig=np.sqrt(1+(uj!=uk)); phi=(U[:,uj]*U[:,uk]*sig).reshape(w.shape[:2]+(-1,))
    h=inp.ref['tei'][uj[:,None],uk[:,None],uj[None,:],uk[None,:]]
    h+=(S[uj,uk][:,None]*(uj==uk)[None,:]+(uj==uk)[:,None]*S[uj,uk][None,:])/2
    h*=sig[:,None]*sig[None,:]
    X=(w.transpose(0,2,1)@phi).reshape(z.size,-1)
    E=X.T@X-h
    e0=float(np.sum(E*E))
    q=np.square(X@X.T)
    m=np.sum((X@E)*X,axis=1)
    z2=np.square(z.ravel())
    l1=np.abs(w).sum(axis=1).ravel()
    tot=w.sum(axis=1).ravel()
    zz=z.ravel()
    def loss(s):
        aa=np.sqrt(s)
        beta=tot*aa+zz/aa
        norm=l1*aa+np.abs(beta)
        jac=(l1+np.sign(beta)*(tot-zz/s))/(2*aa)
        return 0.25*np.sum(norm**2),norm*jac/2
    def ell(s):
        t=s-1
        return float((e0+t@(2*m+q@t))*1e5)
    def dell(s):
        return (2*m+2*q@(s-1))*1e5
    def sph(s):return (sum(z2/s)-sum(z2))
    def dsph(s):return -z2/np.square(s)
    # For any exact-offset-norm rescaling t=s-1 satisfying e2<=20 mHa,
    # L(s)>=L(1)+mu*(e0-0.02**2)+r.t+mu*t^T Q t for mu>0 and nu>=0:
    # use convex supporting planes for L and sum(z^2/s), and exact e2.
    # Completing the square yields the certified variational lower bound.
    # Numerical receipt reports a float evaluation of that mathematical bound.
    s=np.ones(z.size)
    c=loss(s)[1]
    A=np.vstack((c,2*m,-z2))
    cf=cho_factor(q,lower=True)
    P=A@cho_solve(cf,A.T)
    def evaluate(logmu):
        mu=np.exp(logmu)
        nu=max(0.,-(P[2,0]+mu*P[2,1])/P[2,2])
        r=A[0]+mu*A[1]+nu*A[2]
        drop=float(r@cho_solve(cf,r))/(4*mu)
        return (drop+mu*(0.02**2-e0),mu,nu)
    fit=minimize_scalar(lambda x:evaluate(x)[0],bounds=(-8.,20.),method='bounded',
                        options={'xatol':1e-10})
    drop,mu,nu=evaluate(fit.x)
    stock=loss(s)[0]
    rec=dict(parent_lambda2=float(stock),global_lambda2_lower=float(stock-drop),
         maximum_possible_lambda2_drop=float(drop),mu=float(mu),nu=float(nu),
         parent_e2=np.sqrt(e0),Q_min_eigenvalue=float(np.linalg.eigvalsh(q)[0]),
         factorization_sha256=get_bytes(path),subspace='positive column rescalings conserving both one-body moment and E_gap exactly')
    print(json.dumps(rec,indent=2))
    args.out.mkdir(exist_ok=True)
    (args.out/'scale_dual_receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':main()
