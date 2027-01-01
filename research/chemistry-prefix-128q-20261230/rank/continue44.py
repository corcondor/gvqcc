from rank import *
from scipy.optimize import minimize
def run44(n):
    base=np.load('best44.npz')['A']
    start=gram(base)
    G=grad(start)
    fixed=f(start)**2
    def obj(v):
        b=v.reshape(base.shape)
        x=gram(b)-start
        c=grad(x)+T
        return 1.e8*np.sum((c+2*G)*x), 4.e8*((c+G)@b).ravel()
    j=0
    def cb(x):
        nonlocal j
        j+=1
        if j%50==0: print(j,np.sqrt(fixed+1.e-8*obj(x)[0]),flush=True)
    result=minimize(obj,base.ravel(),jac=True,method='L-BFGS-B',callback=cb,options=dict(maxiter=n,maxcor=12,ftol=1.e-14,gtol=1.e-10))
    b=result.x.reshape(base.shape)
    print('final',result.message, np.sqrt(fixed+1.e-8*result.fun),flush=True)
    np.savez('refined44.npz',A=b,B=gram(b))
if __name__=='__main__':run44(500)
