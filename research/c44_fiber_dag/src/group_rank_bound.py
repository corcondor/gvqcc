"""Numerical rank bound for any refit that can change u-vectors in a group subset.

P is the union of all fixed dictionaries, O=I-P. If the remaining g groups
have 44 channels each, O M has image dimension <=44g. The Q/O block of
F-M appears twice in its squared norm. Truncating [sqrt(2) O F Q, O F O]
therefore gives a lower bound independent of the proposed moving dictionaries.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from scipy.sparse.linalg import LinearOperator, eigsh
from donor_screen import packed


def residual_bound(F,D,selected,rank):
    fixed=[j for j in range(len(D)) if j not in selected]
    Q,_=la.qr(np.column_stack([D[j] for j in fixed]),mode='economic',check_finite=False)
    left=F-Q@(Q.T@F)
    cross=left@Q
    outside=left-cross@Q.T
    T=np.column_stack([np.sqrt(2.)*cross,outside])
    n=len(F)
    h=LinearOperator((n,n),matvec=lambda x:T@(T.T@x),matmat=lambda x:T@(T.T@x),dtype=float)
    rng=np.random.default_rng(84307)
    vals,U=eigsh(h,k=rank,which='LA',v0=rng.normal(size=n),tol=2e-12,maxiter=2000)
    # Check the projected stationarity of the computed principal subspace.
    res=la.norm(h@U-U*vals,ord='fro')
    low=1000*la.norm(T-U@(U.T@T),'fro')
    return dict(mutable_groups=selected,rank_cap=rank,relaxed_e2_mha=float(low),
                eigen_residual_fro=float(res),orth_error=float(la.norm(U.T@U-np.eye(rank))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('npz',type=Path);p.add_argument('reference',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
    z=np.load(a.npz);F=np.load(a.reference)['F'];r,b,c=z['W'].shape
    D=packed(z['angle_words'][76:],z['tree_edges']).reshape(len(F),r,b).transpose(1,0,2).copy()
    groups=[[g] for g in range(r)]
    rows=[]
    for ids in groups:
        rows.append(residual_bound(F,D,ids,c*len(ids)));print(rows[-1],flush=True)
        a.out.write_text(json.dumps(rows,indent=2)+'\n')
