"""Augment an all-atom certificate by rebuilding witness vectors from its residual.

Each update Y is analytically orthogonal to any group model. Greedy sweeps
on B-Y_prev accumulate such matrices. The returned dual lower bound follows
from 2< B,Y > - ||Y||^2; it does not require a converged solve.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from scipy.sparse.linalg import cg
from donor_screen import packed

def run(parent,reference,screen,prior,out):
    with np.load(parent) as z:
        groups,rows,_=z['W'].shape
        D=packed(z['angle_words'][76:],z['tree_edges'])
    q,r=la.qr(D,mode='economic',check_finite=False)
    F=np.load(reference)['F'];B=q.T@(F@q)
    outside=la.norm(F-q@B@q.T)**2
    del F,q,D
    u=la.solve_triangular(r.T,np.eye(len(r)),lower=True,check_finite=False)
    u/=la.norm(u,axis=0)
    uu=u.T@u
    cases={(v['d'],v['mask'],v['bias']) for v in json.loads(prior.read_text())['results'] if v['lower_bound_mha']<=20}
    cache={};results=[]
    for case in json.loads(screen.read_text())['results']:
        key=case['d'],case['control'],case['bias']
        if key not in cases:continue
        addresses=np.arange(len(r))
        for i,j in case['pairs']:
            i-=76;j-=76;addresses[i],addresses[j]=addresses[j],addresses[i]
        parts=[]
        for ids in addresses.reshape(groups,rows):
            k=tuple(sorted(ids));idx=np.array(k)
            if k not in cache:
                span,_=la.qr(r[:,idx],mode='economic',check_finite=False)
                h=u[:,idx]-span@(span.T@u[:,idx]);cache[k]=(span,h)
            parts.append((idx,*cache[k]))
        Z=np.zeros_like(B);history=[]
        for iteration in range(8):
            E=B-Z;eu=E@u;v=np.empty_like(u)
            for idx,span,h in parts:
                y=eu[:,idx]-span@(span.T@eu[:,idx])
                t=y-h*((h*y).sum(axis=0)/(1+(h*h).sum(axis=0)))
                n=la.norm(t,axis=0)
                v[:,idx]=t/np.maximum(n,1e-15)
            uv=u.T@v
            H=2*(uu*(v.T@v)+uv*uv.T)
            target=2*np.sum(v*eu,axis=0)
            w,info=cg(H,target,rtol=1e-10,maxiter=300)
            Y=(u*w)@v.T
            Y+=Y.T.copy()
            num=np.einsum('ij,ij->',E,Y);den=np.einsum('ij,ij->',Y,Y)
            if den<=0:break
            Z+=Y*(num/den)
            energy=2*np.einsum('ij,ij->',B,Z)-np.einsum('ij,ij->',Z,Z)
            bound=float(1000*np.sqrt(outside+energy));history.append(bound)
            if bound>20.15:break
        results.append(dict(d=key[0],mask=key[1],bias=key[2],lower_mha=history[-1],history_mha=history))
        out.write_text(json.dumps(dict(float64=True,results=results),indent=2)+'\n')
        print(results[-1],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['parent','ref','screen','prior','output']:p.add_argument(n,type=Path)
    a=p.parse_args();run(a.parent,a.ref,a.screen,a.prior,a.output)
