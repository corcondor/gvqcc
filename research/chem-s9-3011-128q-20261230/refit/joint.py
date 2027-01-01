"""Simultaneously adjust the coefficient basis and identity offsets at fixed w a and fixed total ||a||."""
from grow import *
from rotate import charge

def solve(s,initial,path):
    # w has 127 rows per block. Native offsets a are the 128th optimization row.
    w=initial['W']
    a=initial['H2_I']-w.sum(1)
    d=s.d
    norm2=s.aa.sum()-2*.136127
    assert abs(np.sum(a*a)-norm2)<.0001
    A=a/np.linalg.norm(a,axis=1)[:,None]
    W=w-(w@A[:,:,None])*A[:,None,:]
    G=t(W)@s.G@W
    e,V=np.linalg.eigh(G+.00025*np.eye(w.shape[-1]))
    P=(V/np.sqrt(e)[:,None,:])@t(V)
    P-=(P@A[:,:,None])*A[:,None,:]
    scale=1.0
    def decode(x):
        u=x.reshape(9,128,-1)
        z=w+s.S@u[:,:127]@P
        r=a+scale*u[:,127]
        n=np.sqrt(norm2/(r*r).sum())
        b=r*n
        c=(b*b).sum(1)[:,None,None]
        h=(d-z@b[:,:,None])/c
        y=z+h*b[:,None,:]
        return y,b,z,c,h,n
    def f(x,pen,eps):
        y,b,z,c,h,n=decode(x)
        q,J=s.eval(y@t(y))
        off=b+y.sum(1)
        so=np.hypot(off,eps)
        sy=np.hypot(y,eps)
        L=so+sy.sum(1)
        co=pen*.5*L
        gb=co*(off/so)
        gy=J@y+gb[:,None,:]+co[:,None,:]*(y/sy)
        # y = z + h b^T; h = (d - z b)/(b^T b)
        t1=(gy@b[:,:,None])/c
        gz=gy-t1*b[:,None,:]
        gb+=(t(h)@gy-t(t1)@(z+2*h*b[:,None,:]))[:,0]
        gr=n*scale*(gb-b*(gb*b).sum()/norm2)
        grad=np.concatenate((t(s.S)@gz@t(P),gr[:,None,:]),axis=1)
        return (q-.0004+pen*((L*L).sum()-4*s.base))*.25,grad.ravel()
    x=np.zeros(9*128*46)
    rng=np.random.default_rng(3011)
    u=rng.normal(size=x.size)*1.e-6
    v=rng.normal(size=x.size)
    obj=lambda r:f(r,2.e-7,1e-5)
    num=(obj(u+1e-9*v)[0]-obj(u-1e-9*v)[0])/2e-9
    got=obj(u)[1]@v
    print('directional gradient',num,got,flush=True)
    assert abs(num-got)<1e-7+abs(num)*2e-5
    best=1.e99
    prev=None
    def E(x):
        y=decode(x)[0]
        return s.eval(y@t(y))[0]-.01999999995**2
    for mult,delta,steps in [(1.6e-7,1e-5,145),(2.05e-7,1e-6,240),(2.45e-7,4e-7,260),(2.85e-7,2e-7,240),(3.45e-7,1e-7,180),(4e-7,1e-7,120)]:
        sol=minimize(f,x,args=(mult,delta),method='L-BFGS-B',jac=True,options=dict(maxiter=steps,ftol=1e-18,gtol=1e-14,maxcor=20))
        x=sol.x
        er=E(x)
        print('step',mult,'e2',np.sqrt(er+.01999999995**2),sol.nit,flush=True)
        if er<0:prev=x
        if prev is None:continue
        q=prev
        if er>0:
            # Stay on the manifold even during bisection.
            r=x
            for _ in range(27):
                mid=(q+r)*.5
                if E(mid)<0:q=mid
                else:r=mid
        y,b=decode(q)[:2]
        cost=charge(np.concatenate((y,(y.sum(1)+b)[:,None,:]),axis=1))-s.base
        print('L change',cost,flush=True)
        if cost<best:
            best=cost
            assert abs((b*b).sum()-norm2)<1e-9 and np.max(abs(y@b[:,:,None]-s.d))<2.e-11
            np.savez(path,W=y,H2_I=y.sum(1)+b)
    return best
if __name__=='__main__':
    if not __debug__:raise RuntimeError('use python without -O')
    print('best',solve(Augment(sys.argv[1]),np.load(sys.argv[2],allow_pickle=False),sys.argv[3]))
