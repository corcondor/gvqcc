"""Joint constrained least squares for changed row groupings."""
import numpy as np
from scipy.optimize import minimize
import json,sys,time
from scan import *
def tr(a):return a.swapaxes(-1,-2)
def gram(a):return a@tr(a)

def prepare():
    z=np.load('matrix.npz')
    R=z['R'];A=np.load('refined44.npz')['A']
    Q=z['Q']
    D=(Q@R).transpose(1,0,2).reshape(len(Q[0]),N)
    F=z['F']
    K=D.T@D
    J=D.T@(F@D)
    return K,J,A,R,np.sum(F*F)
def projection(K,J,A,R,total,p):
    pg=p.reshape(g,n)
    k=K[p[:,None],p].reshape(g,n,g,n).transpose(0,2,1,3)
    kk=k[np.arange(g),np.arange(g)]
    r=tr(np.linalg.cholesky(kk))
    ir=np.linalg.inv(r)
    H=tr(ir[:,None])@k@ir[None]
    T=tr(ir)@J[pg[:,:,None],pg[:,None,:]]@ir
    warm=tr(ir)@K[pg[:,:,None],ids.reshape(g,1,n)]@np.linalg.solve(R,A)
    return H,T,warm,ir
def refit(src,p,niter=120):
    H,T,Y,ir=projection(*src,p)
    ht=tr(H).copy()
    def op(B):return (H@B[None]@ht).sum(1)
    base=gram(Y)
    G0=op(base)-T
    e0=src[-1]+np.sum((G0-T)*base)
    w,u=np.linalg.eigh(tr(Y)@Y)
    P=(u*(1/np.sqrt(np.maximum(w,.0005)))[:,None,:])@tr(u)
    def obj(y):
        A=Y+y.reshape(Y.shape)@P
        d=gram(A)-base
        G=op(d)
        return np.sum(d*(G+2*G0))*1.e8,(4.e8*((G+G0)@A@P)).ravel()
    out=minimize(obj,np.zeros(Y.size),method='L-BFGS-B',jac=True,options=dict(maxiter=niter,maxcor=8,ftol=1.e-14,gtol=1.e-9))
    best=Y+out.x.reshape(Y.shape)@P
    return dict(start=np.sqrt(e0),finish=np.sqrt(e0+out.fun*1.e-8),niter=out.nit),ir@best
def main():
    src=prepare()
    z=np.load('scan.npz')
    rows=[]
    best=1
    t=time.perf_counter()
    for index,(a,b) in enumerate(z['p'][:int(sys.argv[1])]):
        p=ids.copy()
        p[[a,b]]=p[[b,a]]
        r,w=refit(src,p,int(sys.argv[2]))
        r.update(i=int(a),j=int(b))
        v=z['base']**2+z['table'][a,b]
        assert abs(r['start']**2-v)<1.e-9
        rows.append(r)
        if r['finish']<best:
            best=r['finish']
            np.savez('best_swapped.npz',p=p,w=w)
        print(index,r,time.perf_counter()-t,flush=True)
        Path('refit.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
