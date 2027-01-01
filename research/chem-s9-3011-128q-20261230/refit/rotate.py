"""Rotate all 46 columns together without changing either contraction."""
import numpy as np
from scipy.optimize import minimize
import sys

def transpose(x):return x.transpose(0,2,1)
def charge(x):return .25*np.sum(np.sum(np.abs(x),axis=1)**2)
def rotate(data,check=True):
    orig=np.concatenate([data['W'],data['H2_I'][:,None,:]],axis=1)
    n,m,c=orig.shape
    i,j=np.triu_indices(c,1)
    scale=1./np.maximum(1.e-4,np.sqrt((orig*orig).sum(1)))
    scale=np.minimum(scale[:,i],scale[:,j])*.2
    def solve(p,base,L):
        A=np.zeros((n,c,c))
        A[:,i,j]=p.reshape(n,len(i))*scale
        A[:,j,i]=-A[:,i,j]
        # R=(I+A)(I-A)^(-1), dR=2(I-A)^(-1) dA (I-A)^(-1)
        Q=np.linalg.inv(np.eye(c)-A)
        X=base@Q
        Y=X*2-base
        B=np.hypot(Y,L)
        norms=B.sum(1)
        d=norms[:,None,:]*(Y/B)
        grad=transpose(X)@d@transpose(Q)
        return .25*(norms**2).sum(), ((grad[:,i,j]-grad[:,j,i])*scale).ravel(),Y
    p=np.zeros(n*len(i))
    if check:
        rng=np.random.default_rng(3011)
        u=rng.normal(size=len(p))*.001
        v=rng.normal(size=len(p))
        f,g,_=solve(u,orig,1e-4)
        num=(solve(u+1e-7*v,orig,1e-4)[0]-solve(u-1e-7*v,orig,1e-4)[0])/2e-7
        print('derivative',num,g@v,flush=True)
        assert np.isclose(num,g@v,rtol=1e-5,atol=1e-5)
    X=orig.copy()
    for d,k in [(1e-5,150),(2e-6,300),(2e-7,400),(2e-8,400),(2e-9,300)]:
        result=minimize(lambda y:solve(y,X,d)[:2],p,method='L-BFGS-B',jac=True,
                        options={'gtol':1e-13,'ftol':2e-15,'maxiter':k,'maxcor':16})
        Z=solve(result.x,X,d)[-1]
        if charge(Z)<charge(X):X=Z
        print('smooth',d,'steps',result.nit,'net lambda',charge(X)-charge(orig),flush=True)
    assert np.max(np.abs(X@transpose(X)-orig@transpose(orig)))<1e-10
    return dict(W=X[:,:-1],H2_I=X[:,-1])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('use python without -O')
    np.savez(sys.argv[2],**rotate(np.load(sys.argv[1],allow_pickle=False)))
