"""Optimize a feasible 7-bit C44 table with one-body coordinates and a variable gap."""
import fit
from fit import *
Ainv=np.linalg.inv(np.linalg.cholesky(K))
Zmat=Ainv@D
baseH=ho(x0)
def geom(v,permutation=None):
    H=baseH-(v@Zmat).reshape(76,76)
    e,T,p=assign(H)
    s=np.sqrt(2*(target-off-np.sum(abs(e)-e)))
    ds=-(Zmat@(T*(1-np.sign(e))@T.T).ravel())/s
    h0=abs(e).sum()+.25*s*s
    dh=-Zmat@(T*np.sign(e)@T.T).ravel()+.5*s*ds
    use=p if permutation is None else permutation
    Y=V.T*e[use]@V-H
    ve=np.empty(76);ve[use]=(V@Y*V).sum(1)
    dc=Zmat@(Y-T*ve@T.T).ravel()
    return norm(Y),dc,s,ds,h0,dh,p
def prj(y,v,s):
    w=y[:,:127]
    a=y[:,127]
    scale=s/norm(a)
    a=a*scale
    av=a[:,None]
    av2=a[:,:,None]
    norm2=(av@av2)
    u=((v@Ainv).reshape(D0.shape)+D0-w@av2)/norm2
    Wp=w+u*av
    x=np.concatenate([Wp,av],axis=1)
    def adj(gt):
        G=gt[:,:127]
        wt=(G@av2)/norm2
        ga=gt[:,127]+(trans(u)@G-trans(wt)@(Wp+u*av))[:,0]
        gs=np.sum(ga*a)/s
        ga=(ga-a*gs/s)*scale
        return np.concatenate([G-wt*av,ga[:,None]],axis=1), Ainv@wt.ravel(),gs
    return x,adj
def optimize(y,d,c,n,eps,ridge=.004,astep=4,dstep=1.,mu=.08,goal=.0196,perm=None):
    w=y[:,:127]
    E,A=np.linalg.eigh(G)
    L,B=np.linalg.eigh(trans(w)@G@w)
    P=(E[:,:,None]*L[:,None,:]+ridge)**(-.5)
    def pre(v):
        h=trans(A)@v[:,:127]@B
        return np.concatenate([A@(P*h)@trans(B),v[:,127,None]*astep],axis=1)
    def unpack(z):
        q=y+pre(z[:y.size].reshape(y.shape))
        v=d+z[y.size:]*dstep
        return q,v
    def obj(z):
        q,v=unpack(z)
        e1,de1,s,ds,h0,dh,p=geom(v,perm)
        x,adj=prj(q,v,s)
        f,g=evaluate2(x[:,:127])
        cost,grad=level(x,eps)
        grad[:,:127]+=c*g
        gx,gv,gs=adj(grad)
        excess=max(0,e1-goal)
        gv+=gs*ds+dh+(c*mu*excess/e1)*de1
        return c*(f-.0001+.5*mu*excess**2)+cost+h0-280,np.concatenate([pre(gx).ravel(),dstep*gv])
    k=0
    def evaluate_trial(z):
        q,v=unpack(z)
        e1,_,s,*_=geom(v,perm)
        x,_=prj(q,v,s);info=evaluate(x)[4]
        ea,_,_,_,_,_,p=geom(v)
        print(k,ea,info['e2'],info['le'],norm(v),np.where(p!=order0)[0],flush=True)
        return x,v
    def cb(z):
        nonlocal k
        k+=1
        if k%40==0:evaluate_trial(z)
    sol=minimize(obj,np.zeros(y.size+len(d)),jac=True,callback=cb,method='L-BFGS-B',options=dict(maxiter=n,maxcor=12,ftol=1.e-14,gtol=1.e-8))
    print(sol.message,flush=True)
    return evaluate_trial(sol.x)
def score(y,d,eps,penalty=1.e6,goal=.01996,limit=.019999998):
    e1,de,s0,ds0,h0,dh0,p=geom(d,order0)
    xx,_=prj(y,d,s0)
    w=xx[:,:127];a=xx[:,127]
    dd=selfgram(w)-B0
    g=(blocks @ dd[None] @ KK).sum(1)
    rc=g+JJ
    M=selfgram(w@a[:,:,None])/np.sum(a*a,axis=1)[:,None,None]
    # E2^2 = 4*(A*r^2+B*r+C)+limit^2. Use the larger real root.
    h=(blocks @ M[None] @ KK).sum(1)
    A=.25*np.sum(M*h)
    B=.50*np.sum(M*rc)
    C=.25*(e2sq-limit**2+np.sum(dd*(2*JJ+g)))
    if C<=0:
        r=0
    elif B*B-4*A*C>1.e-10:
        r=(-B+np.sqrt(B*B-4*A*C))/(2*A)
    else:
        return 1.e5,np.zeros_like(y),np.zeros_like(d),xx
    s=s0/np.sqrt(1+r)
    x,adj=prj(y,d,s)
    cost,gcost=level(x,eps)
    gap=3.914898005+.5*(s*s-s0*s0)
    lam=h0+.25*(s*s-s0*s0)+cost
    eff=np.sqrt(gap*(2*lam-gap))
    ag=gap/eff; bg=(lam-gap)/eff
    q=adj(gcost)[2]
    if r!=0:
        dgds=-2*(B+2*A*r)*(1+r)/s
        mu=-(ag*(q+.5*s)+bg*s)/dgds
        gcost*=ag
        gcost[:,:127]+=mu*((rc+r*h)@x[:,:127])
        gy,gd,gs=adj(gcost)
        gd+=ag*dh0-(.5*ag+bg)*s0*ds0
    else:
        gy,gd,gs=adj(gcost*ag)
        gd+=ag*dh0+gs*ds0
    v=max(e1-goal,0.)
    gd+=penalty*v*de/e1
    return eff+.5*penalty*v*v,gy,gd,x

def improve(y,d,n,eps,ridge=.015,astep=4,dstep=2.,penalty=5.e6,goal=.01973):
    w=y[:,:127]
    E,A=np.linalg.eigh(G)
    L,B=np.linalg.eigh(trans(w)@G@w)
    P=(E[:,:,None]*L[:,None,:]+ridge)**(-.5)
    def pre(v):
        h=trans(A)@v[:,:127]@B
        return np.concatenate([A@(P*h)@trans(B),v[:,127,None]*astep],axis=1)
    def unpack(z):
        q=y+pre(z[:y.size].reshape(y.shape))
        v=d+z[y.size:]*dstep
        return q,v
    def obj(z):
        q,v=unpack(z)
        f,gx,gv,x=score(q,v,eps,penalty,goal)
        return f,np.concatenate([pre(gx).ravel(),dstep*gv])
    k=0
    def inspect(z):
        q,v=unpack(z)
        f,gx,gv,x=score(q,v,eps,penalty,goal)
        info=evaluate(x)[4];e1,_,_,_,_,_,p=geom(v)
        print(k,e1,info['e2'],info['le'],info['gap'],np.where(p!=order0)[0],flush=True)
        return x,v
    def cb(z):
        nonlocal k
        k+=1
        if k%30==0:inspect(z)
    sol=minimize(obj,np.zeros(y.size+len(d)),jac=True,callback=cb,method='L-BFGS-B',options=dict(maxiter=n,maxcor=14,ftol=1.e-14,gtol=1.e-8,maxls=50))
    print(sol.message,flush=True)
    return inspect(sol.x)

if __name__=='__main__':
    initial=evaluate(x0)[4]
    fit.glob=np.sqrt(glob**2+2*(3.914898002-initial['gap']))
    y=runpre(project(x0)[0],2.e6,220,1.e-5,.012)
    save44(y,'fixed')
    d=np.zeros(len(D))
    target=4.065
    y,d=optimize(y,d,7.e6,230,5.e-6,ridge=.012,astep=3,dstep=1.5,mu=.22,goal=.01955)
    save44(y,'fit0')
    target=4.017
    y,d=optimize(y,d,1.2e7,280,5.e-6,ridge=.005,astep=4,dstep=2.,mu=.35,goal=.01982)
    target=3.914898005
    save44(score(y,d,1.e-5)[3],'r0base')
    for k,(n,eps,ds) in enumerate([(220,1.e-5,1.4),(220,2.e-6,2.3),(180,1.e-6,2.)]):
        y,d=improve(y,d,n,eps,dstep=ds)
        np.savez('r0newz%d'%k,x=y,d=d)
        save44(y,'r0news%d'%k)
