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
def attempt(x,reg=.05,eps=0.,shift=.002,ridge=.0004,first=25,correct=50,rounds=2,open_tol=np.inf):
    free[:,:127]=abs(x[:,:127])>eps
    orient=np.zeros_like(x[:,:127])
    # A zero edge can enter with either sign. Check the subgradient interval
    # against least-squares equality multipliers on the current free support.
    if np.isfinite(open_tol):
        f,t,c,J,info=evalall(x)
        M=proj(J)
        d=norm(M,axis=1)
        A=M/d[:,None]
        mu=np.linalg.lstsq(A.T,-proj(t)[0],rcond=1e-11)[0]/d
        u=t+(mu@J.reshape(len(mu),-1)).reshape(t.shape)
        u-=((u*free).sum(1)/free.sum(1)*flat)[:,None,:]
        s=.5*info['gap']/f*(abs(x[:,:127]).sum(1)+abs(x.sum(1)))
        r=u[:,:127]/s[:,None,:]
        ids=(abs(r)>open_tol)&(~free[:,:127])
        print('opening',int(ids.sum()),'support',int(free.sum()),flush=True)
        orient[ids]=-np.sign(r[ids])
        free[:,:127]|=ids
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


def improve(x, best, **params):
    before = best
    for result, gain in attempt(x, **params):
        if gain > best:
            x, best = result, gain
    if best <= before:
        raise ArithmeticError('No feasible improving step')
    print('estimated saving from A9R2', best, flush=True)
    return x, best


def train():
    x, best = x0.copy(), 0.

    # Keep the compressed checkpoint and reread its H2_I contraction.
    for k in range(9):
        x, best = improve(x, best, reg=.003, first=65, correct=80, rounds=2)
    save(x, 'checkpoint')
    x = load('checkpoint.npz')
    best = (f0-evalall(x)[0])*scale
    for k, reg in enumerate([.00065, .0015] + [.00065] * 9):
        x, best = improve(x, best, reg=reg, first=65, correct=80, rounds=2,
                          shift=.001, ridge=.0002, open_tol=1.001 if not k else np.inf)

    save(x, 'result')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    train()
