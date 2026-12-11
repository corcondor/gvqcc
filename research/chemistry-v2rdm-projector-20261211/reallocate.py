#!/usr/bin/env python3
"""Reallocate retained PSD generators with the offset-norm constraint exact."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from dfthcsos.verify import load_inputs
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def main():
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args()
    orig=dict(np.load(a.parent/'submission.npz',allow_pickle=False))
    inp=load_inputs(a.parent/'submission.npz')
    w,z,S=inp.w,inp.W,inp.S
    U=reconstruct_u_vectors(orig['angle_words']/64,orig['tree_edges'])[76:]
    uj,uk=np.tril_indices(76);sig=np.sqrt(1+(uj!=uk))
    phi=(U[:,uj]*U[:,uk]*sig).reshape(w.shape[:2]+(-1,))
    h=inp.ref['tei'][uj[:,None],uk[:,None],uj[None,:],uk[None,:]]
    h+=(S[uj,uk][:,None]*(uj==uk)[None,:]+(uj==uk)[:,None]*S[uj,uk][None,:])/2
    h*=sig[:,None]*sig[None,:]
    X=(w.transpose(0,2,1)@phi).reshape(z.size,-1)
    E=X.T@X-h; e0=float(np.sum(E*E))
    q=np.square(X@X.T);m=np.sum((X@E)*X,axis=1)
    z2=np.square(z.ravel())
    k=int(np.argmax(z2));ids=np.arange(len(z2))!=k
    def restore(s):
        zz=z2[k]/(np.sum(z2)-np.sum(z2[ids]/s))
        x=np.ones(len(z2)); x[ids]=s; x[k]=zz
        return x
    def loss(s):
        x=restore(s); t=x-1
        f=float(e0+t@(2*m+q@t));g=(2*m+2*q@t)
        jac=g[ids]-g[k]*(x[k]**2/z2[k])*z2[ids]/(s*s)
        return f*1e5,jac*1e5
    x0=np.ones(len(z2)-1)
    for span in (0.006, 0.03):
        res=minimize(loss,x0,jac=True,bounds=[(1-span,1+span)]*len(x0),method='L-BFGS-B',
                    options={'maxiter':100,'ftol':1e-13,'gtol':1e-8})
        scales=restore(res.x)
        if np.min(scales)>0:
            x0=res.x
        else:break
    s=np.sqrt(restore(x0).reshape(z.shape));neww=w*s[:,None,:];newz=z/s
    out=dict(orig,W=neww,H2_I=neww.sum(axis=1)+newz)
    a.out.mkdir(exist_ok=True)
    np.savez(a.out/'submission.npz',**out)
    for f in a.parent.glob('angle_k*'): (a.out/f.name).symlink_to(f.resolve())
    rec={'e2_initial':np.sqrt(e0),'e2_final':np.sqrt(loss(x0)[0]/1e5),'scale_range':[float(np.min(s*s)),float(np.max(s*s))],
         'offset_norm_difference':float(np.sum(newz**2)-np.sum(z**2)),
         'cross_moment_difference':float(np.max(np.abs(neww@newz[:,:,None]-w@z[:,:,None]))), 
         'solver_message':str(res.message),'last_solver_iterations':int(res.nit)}
    print(json.dumps(rec,indent=2))
    (a.out/'reallocate_receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':main()
