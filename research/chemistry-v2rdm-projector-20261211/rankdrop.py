#!/usr/bin/env python3
"""Spectral DFTHCSOS rank-drop in the offset-nullspace (research, not submission)."""
import argparse
from hashlib import file_digest
from pathlib import Path
import json
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize
from dfthcsos.verify import load_inputs, evaluate_words
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors, lambda_h2

def energy(U):
    return float(np.sum(np.square(U)))

def solve_direction(X, E, z, mode):
    if mode not in ("axis_offset", "dense"): raise ValueError(mode)
    C = X.shape[0]
    G=X@X.T
    R=(X@E)@X.T
    R=(R+R.T)/2
    N=null_space(z[None])
    Gs=N.T@G@N
    Rs=N.T@R@N
    def loss(q):
        k=float(q@Gs@q)
        return (k*k-2*q@Rs@q, 4*(k*Gs@q-Rs@q))
    starts=[]
    for i in range(C):
        if abs(z[i])<=1e-15: starts.append(np.eye(C)[i])
        for j in range(i+1,C):
            v=np.zeros(C); v[i],v[j]=z[j],-z[i]
            n=np.linalg.norm(v)
            if n>1e-15: starts.append(v/n)
    q0=np.asarray(starts)@N
    seed=sorted(range(len(q0)), key=lambda i:loss(q0[i])[0])[:5]
    if mode=="axis_offset": return N@q0[seed[0]]
    t,V=np.linalg.eigh(Gs)
    s,W=np.linalg.eigh(Rs)
    cand=[]
    def normalized_loss(a):
        n=np.linalg.norm(a)
        q=a/n
        f,g=loss(q)
        return f*1e5, (g-q*(q@g))*(1e5/n)
    for q in [*[q0[i] for i in seed],*V[:,:4].T,*W[:,-4:].T]:
        q=q/np.linalg.norm(q)
        cand.append(q)
        res=minimize(normalized_loss,q,jac=True,method='L-BFGS-B',
            options={'maxiter':300,'ftol':1e-13,'gtol':1e-9})
        if np.isfinite(res.fun): cand.append(res.x/np.linalg.norm(res.x))
    assert cand
    return N@min(cand,key=lambda q:loss(q)[0])

def orthogonal_completion(a):
    i=int(np.argmax(np.abs(a)))
    u=a.copy();u[i]+=1. if a[i]>=0 else -1.
    u/=np.linalg.norm(u)
    H=np.eye(len(a))-2*np.outer(u,u)
    K=H[:,[j for j in range(len(a)) if j!=i]]
    assert np.linalg.norm(K.T@a)<1e-10
    return K

def hash_file(path):
    with path.open('rb') as f:return file_digest(f,'sha256').hexdigest()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('parent',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    orig=dict(np.load(a.parent/'submission.npz',allow_pickle=False))
    inp=load_inputs(a.parent/'submission.npz')
    w,z,S=inp.w,inp.W,inp.S
    dims=w.shape
    angles=orig['angle_words']; edges=orig['tree_edges']
    U=reconstruct_u_vectors(angles/64,edges)[76:]
    uj,uk=np.tril_indices(76)
    sig=np.sqrt(1+(uj!=uk)); phi=(U[:,uj]*U[:,uk]*sig).reshape(dims[:2]+(-1,))
    h=inp.ref['tei'][uj[:,None],uk[:,None],uj[None,:],uk[None,:]]
    h+=(S[uj,uk][:,None]*(uj==uk)[None,:]+(uj==uk)[:,None]*S[uj,uk][None,:])/2
    h*=sig[:,None]*sig[None,:]
    X=(w.transpose(0,2,1)@phi)
    E=X.reshape(-1,X.shape[-1]).T@X.reshape(-1,X.shape[-1])-h
    e2=float(np.linalg.norm(E))
    aug=np.concatenate((w,orig['H2_I'][:,None,:]),axis=1)
    norm_iter=0.25*np.square(np.abs(aug).sum(1)).sum(1)
    norm_cert=0.25*np.abs(aug@aug.transpose(0,2,1)).sum((1,2))
    all_phi=phi.reshape(-1,phi.shape[-1])
    d=np.linalg.eigvalsh(all_phi@all_phi.T)
    a.out.mkdir(parents=True,exist_ok=True)
    receipt={'shape':list(dims),'parent_npz_sha256':hash_file(a.parent/'submission.npz'),
       'angle_kmb_sha256':{f.name:hash_file(f) for f in sorted(a.parent.glob("angle_k*"))},
       'parent_e2':e2,'lambda2_per_block':norm_iter.tolist(),'lower_bound_per_block':norm_cert.tolist(),
       'lambda2':float(norm_iter.sum()),'lower_bound':float(norm_cert.sum()), 'min_squared_projector_singular_value':float(d[0]),
       'rank_projectors':int(np.count_nonzero(d>1e-10)),
       'min_w_rank':int(min(np.linalg.matrix_rank(m) for m in w)),'trials':[]}
    print(json.dumps({k:v for k,v in receipt.items() if k!='angle_kmb_sha256'},indent=2),flush=True)
    for mode in ('axis_offset','dense'):
        er=E.copy()
        nw=[]; nz=[]; block=[]
        for r,(x,zz,ww) in enumerate(zip(X,z,w)):
            q=solve_direction(x,er,zz,mode)
            assert abs(q@zz)<1e-10 and abs(q@q-1)<1e-10, (q@zz,q@q)
            t=q@x
            er-=np.outer(t,t)
            K=orthogonal_completion(q)
            nw.append(ww@K); nz.append(zz@K)
            block.append({'after_rank_drop_error_2':float(np.linalg.norm(er)),
                          'removed_X_norm_squared':float(t@t),'z_dot_q':float(q@zz)})
        nw,nz=np.array(nw),np.array(nz)
        candidate=dict(orig,W=nw,H2_I=nz+nw.sum(axis=1))
        dst=a.out/mode
        dst.mkdir(exist_ok=True)
        np.savez(dst/'submission.npz',**candidate)
        for f in a.parent.glob("angle_k*"):
            (dst/f.name).symlink_to(f.resolve())
        mx=np.max(np.abs((nw@nz[:,:,None])[:,:,0]-(w@z[:,:,None])[:,:,0]))
        trial={'mode':mode,'C':dims[2]-1,'e2_local':float(np.linalg.norm(er)),
               'e2_blocks':block,'max_cross_moment_delta':float(mx),
               'offset_squared_norm_drift':energy(nz)-energy(z),
               'lambda_2':lambda_h2(nw,nz),'npz_sha256':hash_file(dst/'submission.npz')}
        receipt['trials'].append(trial)
        print(json.dumps(trial,indent=2),flush=True)
    (a.out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
if __name__=='__main__': main()
