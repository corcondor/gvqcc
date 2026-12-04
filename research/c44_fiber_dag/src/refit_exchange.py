"""Variable projection for a group-local donor exchange with exact block PSD updates."""
from pathlib import Path
import argparse,json
import numpy as np
import scipy.linalg as la
from scipy.optimize import linear_sum_assignment
from donor_screen import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def run(z, words, F, h0, constant, sweeps, output):
    r,b,c=z['W'].shape; edges=z['tree_edges']
    u=reconstruct_u_vectors(words/64.,edges)
    mats=packed(words,edges)
    g=mats[:,76:].reshape(len(F),r,b).transpose(1,0,2)
    xold=np.einsum('gnb,gbc->gnc',packed(z['angle_words'][76:],edges).reshape(len(F),r,b).transpose(1,0,2),z['W'])
    d0=z['H2_I']-z['W'].sum(1)
    contraction=np.concatenate(list(xold),axis=1)@d0.ravel()
    q,l=map(np.array,zip(*[la.qr(p,mode='economic',check_finite=False) for p in g]))
    qflat=np.concatenate(list(q),axis=1)
    K=(qflat.T@qflat).reshape(r,b,r,b).transpose(0,2,1,3).copy()
    y=q.transpose(0,2,1)@xold
    a=y@y.transpose(0,2,1)
    err=np.stack([sum(K[t,s]@a[s]@K[s,t] for s in range(r))-q[t].T@F@q[t] for t in range(r)])
    history=[]
    for it in range(sweeps+1):
        if it in [0,4,16,64,sweeps]:
            x=(q@y).transpose(1,0,2).reshape(len(F),-1)
            e2=la.norm(x@x.T-F)*1000
            history.append({'sweep':it,'e2':float(e2)})
            print(output,it,e2,flush=True)
        if it==sweeps: break
        for t in range(r):
            target=a[t]-err[t]
            ev,v=la.eigh((target+target.T)/2,subset_by_index=[b-c,b-1],check_finite=False)
            y[t]=v*np.sqrt(np.maximum(ev,0))
            next_a=y[t]@y[t].T;delta=next_a-a[t];a[t]=next_a
            for s in range(r):err[s]+=K[s,t]@delta@K[t,s]
    w=np.stack([la.solve_triangular(v,k,check_finite=False)for v,k in zip(l,y)])
    d=la.lstsq(x,contraction,cond=1e-9,check_finite=False)[0]
    i,j=np.tril_indices(76);s=np.where(i==j,1.,np.sqrt(2.))
    head=mats[:,:76]
    def one(offset,jac=False):
        h=h0-x@offset;H=np.empty((76,76));H[i,j]=H[j,i]=h/s
        ev,V=la.eigh(H,check_finite=False)
        _,ix=linear_sum_assignment(-np.abs(u[:76]@V))
        residual=h-head@ev[ix]
        gap=constant+np.sum(np.abs(ev)-ev)+0.5*np.sum(offset**2)
        if jac:
            J=-x+head@(((V[i]*V[j])[:,ix]*s[:,None]).T@x)
            return residual,J,gap
        return float(la.norm(residual)),float(gap)
    for _ in range(20):
        er,gap=one(d)
        if er<.01999:break
        res,J,_=one(d,True)
        step=la.lstsq(J,-res,cond=1e-8,check_finite=False)[0]
        trial=min([d+t*step for t in (0,.015625,.03125,.0625,.125,.25,.5,1)],key=lambda v:one(v)[0])
        if np.allclose(d,trial,atol=1e-14,rtol=0):break
        d=trial
    e1,gap=one(d)
    history[-1].update(e1=1000*e1,gap=gap)
    output.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(output/'submission.npz',**dict(z,W=w,H2_I=w.sum(1)+d.reshape(r,c),angle_words=words,U=u[76:].reshape(r,b,76)))
    (output/'history.json').write_text(json.dumps(history,indent=2))
    return history
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for n in ['source','extended','reference','output']:ap.add_argument(n,type=Path)
    ap.add_argument('--exchange',type=int,nargs=2);ap.add_argument('--sweeps',type=int,default=64);ap.add_argument('--words',type=Path)
    a=ap.parse_args();z=dict(np.load(a.source));ref=np.load(a.reference);words=z['angle_words'].copy()
    if a.words:words=np.load(a.words)['angle_words']
    if a.exchange:words[a.exchange[0]]=np.load(a.extended)['words'][a.exchange[1]]
    run(z,words,ref['F'],ref['h0'],float(ref['const']),a.sweeps,a.output)
