from fit import *
def posproj(y):
    a0=y[:,127]
    s=glob/norm(a0)
    a=a0*s
    u=y[:,:127]
    den=u@a[:,:,None]
    r= -D0/np.maximum(den,1.e-10)
    z=u*r
    def adj(g,h):
        d=np.sum(g*z,axis=2,keepdims=True)/np.maximum(den,1.e-10)
        ga=h-(d*u).sum(axis=1)
        return np.concatenate([g*r-d*a[:,None],(s*ga-a*s*np.sum(ga*a)/glob**2)[:,None]],axis=1)
    return z,a,adj
def flooropt(x,n,mu=1.):
    y=np.concatenate([np.maximum(-x[:,:127]*np.sign(x[:,127,None]),0),abs(x[:,127,None])],axis=1)
    def obj(v):
        z,a,adj=posproj(v.reshape(y.shape))
        f,g=evaluate2(z)
        slack=(z.sum(1)-a+0.0003).clip(min=0)
        return (f+.5*mu*(slack**2).sum())*1.e7,adj(g+mu*slack[:,None],-mu*slack).ravel()*1.e7
    k=0
    def cb(v):
        nonlocal k
        k+=1
        if k%40==0:
            z,a,adj=posproj(v.reshape(y.shape));f,g=evaluate2(z)
            print(k,2*np.sqrt(f),np.min(a-z.sum(1)),flush=True)
    bounds=[(0.,None)]*y.size
    sol=minimize(obj,y.ravel(),bounds=bounds,jac=True,callback=cb,method='L-BFGS-B',options=dict(maxiter=n,maxcor=15,ftol=1.e-14,gtol=1.e-8))
    z,a,adj=posproj(sol.x.reshape(y.shape))
    yp=np.concatenate([-z,a[:,None]],axis=1)
    print('end',sol.nit,np.min(a-z.sum(1)),evaluate(yp)[4],flush=True)
    return yp
if __name__=='__main__':
    x=flooropt(np.load('path2.npy'),420,.02)
    save44(x,'floor0')
    np.save('floor0',x)
