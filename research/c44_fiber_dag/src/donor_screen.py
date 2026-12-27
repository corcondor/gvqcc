"""Exact fixed-rank warm-start error after changing a single address to a donor.

For source group span Q, u is its unit dual to the atom being removed. On the
common 126-dimensional subspace every old factor is unchanged. The displaced
factor is projected onto the span of the donor and the common subspace.
The Gram update has rank at most two and is evaluated without reconstructing
the four-index tensor for each proposal.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def packed(words, edges):
    U = reconstruct_u_vectors(words / 64., edges)
    i, j = np.tril_indices(76)
    return ((U[:, i] * U[:, j]) * np.where(i == j, 1., np.sqrt(2.))).T.copy()

def screen(source, extended, domains, reference):
    z = np.load(source)
    F = np.load(reference)['F']
    words = np.load(extended)['words']
    old = np.arange(len(z['angle_words']))
    assert np.array_equal(z['angle_words'], words[old])
    donor_ids = np.asarray(json.loads(domains.read_text())['extra'])
    assert len(set(donor_ids)&set(old))==0
    A = packed(words, z['tree_edges'])
    donors = A[:, donor_ids]
    W = z['W']
    groups,rows,_ = W.shape
    D = A[:, 76:len(old)].reshape(len(F),groups,rows).transpose(1,0,2)
    X = D @ W
    all_x = np.concatenate(X, axis=1)
    residual = all_x @ all_x.T - F
    base = np.sum(residual**2)
    proposals=[]
    for group, (atoms,x) in enumerate(zip(D,X)):
        q,r = la.qr(atoms,mode='economic')
        E = q @ la.solve_triangular(r.T, np.eye(rows),lower=True)
        E /= np.linalg.norm(E,axis=0)
        U = donors-q@(q.T@donors)
        U /= np.linalg.norm(U,axis=0)
        # Coordinates of the donor outside Q minus the deleted dual direction.
        alpha = E.T @ donors
        rho = np.linalg.norm(donors-q@(q.T@donors),axis=0)
        den = alpha**2+rho**2
        ce = -rho**2/den
        cu = alpha*rho/den
        B = x.T @ E
        t = x @ B
        mag = np.sum(B**2,axis=0)[:,None]
        scalar = np.sum(E*t,axis=0)[:,None]
        dt = ce*scalar
        dn2=ce**2+cu**2
        rt = residual@t
        re = residual@E
        ru = residual@U
        drt = ce*np.sum(E*rt,axis=0)[:,None] + cu*(rt.T@U)
        drd = ce**2*np.sum(E*re,axis=0)[:,None] + 2*ce*cu*(E.T@ru) + cu**2*np.sum(U*ru,axis=0)
        obj = base + 4*drt + 2*mag*drd + 2*dn2*np.sum(t**2,axis=0)[:,None] + 2*dt**2 + 4*mag*dt*dn2 + mag**2*dn2**2
        for h,k in np.ndindex(obj.shape):
            proposals.append(dict(group=group,address=int(76+group*rows+h),donor=int(donor_ids[k]),e2_warm_mha=float(1000*np.sqrt(obj[h,k]))))
        h,k=np.unravel_index(np.argmin(obj),obj.shape)
        delta=ce[h,k]*E[:,h]+cu[h,k]*U[:,k]
        xx=all_x.copy();xx[:,group*W.shape[2]:(group+1)*W.shape[2]]+=np.outer(delta,B[:,h])
        exact=np.sum((xx@xx.T-F)**2);np.testing.assert_allclose(exact,obj[h,k],rtol=2e-9,atol=1e-16)
    proposals.sort(key=lambda x:x['e2_warm_mha'])
    return dict(base_mha=float(1000*np.sqrt(base)),candidates=len(proposals),top=proposals[:100],group_best=[next(x for x in proposals if x['group']==g) for g in range(groups)])

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for n in ['source','extended','domains','reference','output']:
        ap.add_argument(n,type=Path)
    a=ap.parse_args(); res=screen(a.source,a.extended,a.domains,a.reference);a.output.write_text(json.dumps(res,indent=2)); print(res['group_best'],flush=True)
