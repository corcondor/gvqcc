"""Project clipped coefficients using a small constrained inverse, then retrace the physical boundary."""
from full import *
import full

def pcg(H,P,b,n):
    r=b.copy()
    z=P(r)
    p=z.copy()
    old=r@p
    result=np.zeros_like(p)
    for j in range(n):
        w=H(p);curv=w@p
        if curv<=0:
            print('indefinite',j)
            break
        t=old/curv
        result+=t*p
        r-=t*w
        z=P(r);new=r@z
        p=z+(new/old)*p
        old=new
    return result
def clip(x,y,P,sign,maxflip=64):
    ids=set()
    corrected=y
    tangent=P
    for _ in range(10):
        extra=np.where((sign*(x.ravel()+corrected)<0))[0]
        if not len(extra):return corrected,list(ids),tangent
        ids.update(extra)
        if len(ids)>maxflip:break
        idx=sorted(ids)
        def col(i):
            e=np.zeros(sz)
            e[i]=1
            return P(e)
        X=np.array([col(i)for i in idx])
        L=np.linalg.cholesky(X[:,idx])
        U=np.linalg.solve(L,X)
        corrected=y-U.T@np.linalg.solve(L,(x.ravel()+y)[idx])
        corrected[idx]=-x.ravel()[idx]
        def tangent(r):return P(r)-U.T@(U@r)
    return None,[],None
def attempt(x,reg=.05,eps=0.,shift=.002,ridge=.0004,first=25,correct=50,rounds=2):
    free[:,:127]=abs(x[:,:127])>eps
    orient=np.zeros_like(x[:,:127])
    fixed=free.copy()
    g=model(x,orient)
    F=full.F
    print('g',norm(g),'dual',F.mu,flush=True)
    P=coupled(shift,ridge,6.+reg)
    sign=np.sign(x);sign[:,:127]+=orient;sign[:,127]=0
    sign=sign.ravel()
    def H(v):return F.lin(v)+reg*v
    y=pcg(H,P,-g,first)
    print('step',norm(y),flush=True)
    w=x[:,:127]
    B=w@w.transpose(0,2,1)
    j=JJ+(blocks@(B-B0)[None]@KK).sum(1)
    for i in range(rounds+1):
        for sc in [1.,.5,.1,.02]:
            z,ids,T=clip(x,y*sc,P,sign)
            if z is not None:break
        if z is None:break
        dy=z.reshape(x.shape)
        print('trial norm',norm(z),'clip',len(ids),flush=True)
        free.ravel()[ids]=False
        b=transition(x,dy)
        changed=(sign.reshape(x0.shape)*b<0);changed[:,127]=0
        if changed.any():b[changed]=0;free[changed]=False
        if i or not rounds:
            y1,gain,info,_,cs,ok=retract(b,nt=10)
            print('trial',i,'gain',gain,'perm',info['perm'],'ok',ok,'slack',cs[:3],flush=True)
            if ok:yield y1,gain
        free[:]=fixed
        if i==rounds:break
        d=b[:,:127]-w
        e=d-dy[:,:127]
        R=d@d.transpose(0,2,1)+w@e.transpose(0,2,1)+e@w.transpose(0,2,1)
        drift=np.zeros_like(x)
        drift[:,:127]=F.mu[1]*(j@e+(blocks@R[None]@KK).sum(1)@w)
        rhs=-g-H(z)-F.p(drift).ravel()
        y=z+pcg(H,T,rhs,correct)
        y[ids]=-x.ravel()[ids]
def starting_point():
    if family=='A9':
        return x0.copy()
    x=x0.copy()
    x[:,:127][abs(x[:,:127])<2e-8]=0
    free[:,:127]=x[:,:127]!=0
    b,gain,info,_,c,ok=retract(exact(x),7)
    assert ok and gain>0
    save(b,'seed')
    return load('seed.npz')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    x=starting_point()
    params=(dict(reg=.005,first=100,correct=110,rounds=3) if family=='A9'
            else dict(reg=4.,first=22,correct=35,rounds=1))
    best=0.
    for epoch in range(2 if family=='A9' else 1):
        last=best
        for result,gain in attempt(x,**params):
            if gain>best:
                best=gain
                x=result
        if last==best:
            raise RuntimeError('No improvement in the local model')
        print(family,epoch+1,'estimated cost reduction',best,flush=True)
        save(x,'first' if family=='A9' and epoch==0 else 'result')
