"""Find a one-body feasible point in the full joint dictionary, then realize it using C44 factors."""
import argparse,json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.optimize import linear_sum_assignment
from donor_screen import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def run(z,zold,ref,out):
    w=z['W'];R,B,C=w.shape;edges=z['tree_edges'];words=z['angle_words']
    ops=z['H2_I']-w.sum(1)
    A=packed(words[76:],edges)
    oldA=packed(zold['angle_words'][76:],edges)
    oldW=zold['W'];oldD=zold['H2_I']-oldW.sum(1)
    priorCoeff=np.einsum('rbc,rc->rb',oldW,oldD).ravel()
    H0=ref['h0'];const=float(ref['const']);f=ref['F']
    goal=oldA@priorCoeff
    q,l=la.qr(A,mode='economic',check_finite=False)
    v=q.T@goal
    OH=packed(words[:76],edges);U=reconstruct_u_vectors(words[:76]/64,edges)
    I,J=np.tril_indices(76);s=np.where(I==J,1,np.sqrt(2))
    def evaluate(x,jac=False):
        h=H0-q@x;H=np.zeros((76,76));H[I,J]=H[J,I]=h/s;e,V=la.eigh(H,check_finite=False)
        perm=linear_sum_assignment(-abs(U@V))[1]
        r=h-OH@e[perm]
        if not jac:return r@r
        jac=-q+OH@(((V[I]*V[J])[:,perm]*s[:,None]).T@q)
        return r,jac
    hist=[];out.mkdir(exist_ok=True)
    base_coef=np.einsum('rbc,rc->rb',w,ops)
    def record(x,name):
        coef=la.solve_triangular(l,x,check_finite=False).reshape(R,B)
        # Best offsets at current factors, then the minimum Euclidean
        # parameter change to fit each exact requested group contraction.
        byGroup=A.reshape(len(A),R,B).transpose(1,0,2)
        H=byGroup@w;t=(byGroup@coef[...,None])[...,0]
        d=np.stack([la.lstsq(h,tt,check_finite=False)[0] for h,tt in zip(H,t)])
        dw=coef-(w@d[...,None])[...,0]
        neww=w+dw[...,None]*d[:,None,:]/(d*d).sum(1)[:,None,None]
        xx=np.concatenate(list(byGroup@neww),axis=1)
        err=1000*np.sqrt(evaluate(x));E2=1000*la.norm(xx@xx.T-f)
        resid=la.norm(xx@d.ravel()-q@x); assert resid<1e-8
        rec=dict(method=name,e1_mha=float(err),e2_mha=float(E2),contract_defect=float(resid))
        hist.append(rec);print(rec,flush=True)
        if err<20:np.savez_compressed(out/'feasible.npz',**dict(z,W=neww,H2_I=neww.sum(1)+d))
    record(v,'project-old-contraction')
    for i in range(25):
        r,j=evaluate(v,True);er=1000*la.norm(r)
        if er<19.99995:break
        # t is in orthonormal contraction coordinates. A first-order normal
        # level correction normally suffices without an ill-conditioned solve.
        grad=j.T@r
        step=-grad*max(0.,r@r-.0199998**2)/(2*(grad@grad))
        tests=[(evaluate(v+a*step),v+a*step)for a in [1,1.5,2,4,.5,.25,.1,.03]]
        best,new=min(tests,key=lambda z:z[0])
        if best>=r@r-1e-15:
            # Recompute the assignment after traversing competing cells.
            big=la.lstsq(j,-r,cond=1e-7,lapack_driver='gelsy')[0]
            alt=[(evaluate(v+a*big),v+a*big)for a in [1,.75,.5,.25,.125,.0625,.03,.01,.003]]
            best,new=min(alt,key=lambda z:z[0])
            if best>=r@r-1e-15:break
        v=new;record(v,f'full-dictionary-lift-{i}')
    (out/'lift.json').write_text(json.dumps(hist,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for x in ('candidate','parent','ref','output'):p.add_argument(x,type=Path)
 a=p.parse_args();run(dict(np.load(a.candidate)),dict(np.load(a.parent)),np.load(a.ref),a.output)
