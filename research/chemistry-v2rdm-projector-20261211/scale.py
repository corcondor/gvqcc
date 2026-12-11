#!/usr/bin/env python3
"""Scale PSD generators while preserving one-body moments and SOS gap."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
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
    admissible=(0.02-3e-12)**2*1e5
    constraints=[{'type':'eq','fun':sph,'jac':dsph},
                 {'type':'ineq','fun':lambda v:admissible-ell(v),'jac':lambda v:-dell(v)}]
    s=np.ones(z.size)
    valid=[s]
    def record(y):
        if np.min(y)>0 and ell(y)<=admissible+1e-9 and abs(sph(y))<1e-8: valid.append(y.copy())
    # Derivative check on the unconstrained local model.
    d=np.linspace(-.5,.5,z.size)
    eps=1e-6
    assert abs((loss(s+eps*d)[0]-loss(s-eps*d)[0])/(2*eps)-loss(s)[1]@d)<2e-7
    res=minimize(loss,s,jac=True,bounds=[(.9,1.1)]*len(s),method='SLSQP',
        constraints=constraints,callback=record,
        options={'maxiter':95,'ftol':2e-12,'disp':True})
    record(res.x)
    best=min(valid,key=lambda v:loss(v)[0])
    # Reimpose the gap in closed form without moving the one-body operator.
    k=int(np.argmax(z2)); prev=best[k]; indices=np.arange(len(z2))!=k
    best[k]=z2[k]/(np.sum(z2)-np.sum(z2[indices]/best[indices]))
    s=np.sqrt(best.reshape(z.shape))
    neww=w*s[:,None,:]
    newz=z/s
    anchor_delta=best[k]-prev
    out=dict(orig,W=neww,H2_I=neww.sum(axis=1)+newz)
    a=args.out
    a.mkdir(exist_ok=True)
    np.savez(a/'submission.npz',**out)
    for f in args.parent.glob('angle_k*'): (a/f.name).symlink_to(f.resolve())
    rec={
        'success':bool(res.success),'solver_message':res.message,'iterations':int(res.nit),
        'lambda2_baseline':float(loss(np.ones(len(best)))[0]),'lambda2_candidate':float(loss(best)[0]),
        'e2':np.sqrt(ell(best)/1e5),'initial_e2':np.sqrt(e0),
        'gap_anchor_delta_scale':float(anchor_delta),'nontrivial_scales':int(np.sum(np.abs(best-1)>1e-10)),
        's_range':[float(np.min(best)),float(np.max(best))],
        'moment_delta_max':float(np.max(np.abs((neww@newz[:,:,None])-(w@z[:,:,None])))),
        'offset_squared_norm_delta':float(np.sum(newz**2)-np.sum(z**2)),
        'parent_npz_sha256':get_bytes(path),'candidate_npz_sha256':get_bytes(a/'submission.npz')}
    print(json.dumps(rec,indent=2),flush=True)
    (a/'scaling_receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':main()
