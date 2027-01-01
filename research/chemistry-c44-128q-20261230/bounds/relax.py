"""Simultaneous rank certificates for several orderings of the same nine groups.

Use PR 710's matrix.py, rank.py and continue44.py first. No submission is
produced. Only the final checked dual matrices certify a numerical lower bound.
"""
import json
import sys
import time
from rank import F,H,Ht,T,f,np,power,z

if not __debug__:
    raise RuntimeError('Enable assertions')
start=time.perf_counter()

def load(c):
    return np.load(('refined' if c==44 else 'best')+str(c)+'.npz')['B']

def tr(X):return X.swapaxes(-1,-2)
def sym(X):return (X+tr(X))*.5
def scale(order):
    I=np.arange(9)
    idx=np.concatenate([np.arange(i*127,(i+1)*127) for i in order])
    gram0=z['H']
    L=tr(np.linalg.cholesky(gram0[idx[:,None],idx]))
    R=tr(np.linalg.cholesky(gram0[idx[::-1,None],idx[::-1]]))[::-1,::-1]
    l=L.reshape(9,127,9,127)[I,:,I,:][np.argsort(order)]
    r=R.reshape(9,127,9,127)[I,:,I,:][np.argsort(order)]
    return l,tr(r)
order=[2,6,5,0,7,8,1,3,4]
def kth(s,k,mu=0):
    # maximize 2<s,t> - sum of k largest t^2 - mu*||t||²
    lo=np.zeros(len(s))
    hi=s[:,0].copy()
    if mu==0:
        u=np.cumsum(s[:,::-1],axis=1)[:,::-1][:,:k]/(k-np.arange(k))
        return np.maximum(s,np.min(u,axis=1)[:,None])
    for _ in range(31):
        mid=(lo+hi)/2
        # max linear form over inner top-r mask with fractional total k.
        more=np.minimum(1,np.maximum(0,s/mid[:,None]-mu)).sum(axis=1)>k
        lo=np.where(more,mid,lo)
        hi=np.where(more,hi,mid)
    return np.minimum(np.maximum(s/(1+mu),hi[:,None]),s/mu)

def op(B): return ((H@B[None])@Ht).sum(1)
def psd(B):
    d,U=np.linalg.eigh(B)
    return (U*np.maximum(d,0.)[:,None,:])@tr(U)
def cone(Z):
    d,U=np.linalg.eigh(Z)
    return (U*np.minimum(d,0.)[:,None,:])@tr(U)

def run_multi(orders,weights,n,c,result,tau=.16,sigma=1.5,depth=9,init=None,check_every=25):
    # Maps onto the nine diagonal rectangles in each order.
    L,S=(np.stack(t) for t in zip(*(scale(order) for order in orders)))
    w=np.array(weights)[:,None,None,None]
    def p(b):return L@b@S
    def adj(x):return sym((w*(tr(L)@x@tr(S))).sum(axis=0))
    if isinstance(init,str):
        prev=np.load(init+'.npz')
        B=prev['B']
        Z=p(B)
        for i,key in enumerate(orders):
            hits=np.all(np.array(key)==prev['orders'],axis=1)
            if hits.any():
                Z[i]=prev['Z'][np.argmax(hits)]
            else:
                u,d,v=np.linalg.svd(Z[i])
                t=kth(d,c,.0001)
                Z[i]=(u*t[:,None,:])@v
    else:
        B=(load(127)+load(44))*.5 if init is None else init
        Z=p(B)
    hist=[];best=1
    for k in range(n):
        P=p(B)
        G=op(B)-T+adj(Z-P)
        U=psd(B-tau*G)
        Y=Z+sigma*p(2*U-B)
        u,d,v=np.linalg.svd(Y)
        t=kth(d.reshape(-1,d.shape[-1])/sigma,c,1/sigma).reshape(d.shape)
        A=(u*t[...,None,:])@v
        dB=U-B;dZ=A-Z
        norm=power(dB)+tau/sigma*(w*dZ*dZ).sum()
        if k%check_every==0 or k==n-1:
            raw=f(U)
            o=np.linalg.svd(p(U),compute_uv=False)
            t=kth(o.reshape(-1,o.shape[-1]),c,0).reshape(o.shape)
            penalty=(np.sum(t[:,:,:c]**2,axis=(1,2))-np.sum(o**2,axis=(1,2)))
            primal=raw**2+np.dot(weights,penalty)
            n0=-(G+dB/tau)
            print(k,'p',primal**.5,'raw',raw,'single',np.sqrt(raw**2+penalty),'norm',norm**.5,'dt',time.perf_counter()-start,flush=True)
            if norm<best:
                best=norm
                np.savez(result+'.npz',B=U,Z=A,n0=n0,orders=orders,weights=weights,c=c)
        # Extrapolate weighted residuals. The certificate is checked independently.
        hist.append((U,A,dB,dZ))
        B=U;Z=A
        if len(hist)>depth:hist.pop(0)
        if k<depth//2:continue
        D=np.stack([q.ravel() for _,_,q,_ in hist])
        E=np.stack([(q*np.sqrt(w)).ravel() for _,_,_,q in hist])
        K=D@D.T+tau/sigma*(E@E.T)
        w0=np.linalg.solve(K+np.eye(len(K))*1e-11*np.trace(K),np.ones(len(K)))
        w0/=w0.sum()
        if abs(w0).max()<200:
            B=sum(a*b for a,(b,_,_,_) in zip(w0,hist))
            Z=sum(a*z for a,(_,z,_,_) in zip(w0,hist))
one=[7, 5, 6, 4, 2, 3, 8, 1, 0]
two=[7, 2, 0, 3, 8, 4, 1, 6, 5]

def certificate(name,steps=360):
    inp=np.load(name+'.npz')
    B,Z,n0,orders,w,c=[inp[k] for k in ['B','Z','n0','orders','weights','c']]
    c=int(c)
    assert abs(np.sum(w)-1)<1e-14 and min(w)>0
    L,R=(np.stack(t)for t in zip(*(scale(order)for order in orders)))
    D=Z-L@B@R
    # Compress the average dual residual onto the negative semidefinite cone.
    n0=cone(sym(n0))
    g=sym(T-op(B)-sym((w[:,None,None,None]*(tr(L)@D@tr(R))).sum(0))-n0)
    d=g.copy()
    p=d.copy()
    x=np.zeros_like(d)
    for k in range(steps):
        a=op(p)
        h=power(d)/(p*a).sum()
        x+=h*p
        t=d-h*a
        p=t+(power(t)/power(d))*p
        d=t
        if (k+1)%50==0:print('cg',k+1,np.linalg.norm(d),flush=True)
        if power(d)<1.e-32:break
    V=z['Q']
    U=V.transpose(1,0,2).reshape(len(F),-1)
    Dual=U@np.linalg.inv(U.T@U)
    def lift(V,X,W):
        return V@(X@W.T.reshape(9,127,-1)).reshape(9*127,-1)
    # Lift residual CG error with the biorthogonal columns before the physical QR check.
    F0=F-lift(U,B+x,U)-lift(Dual,g-op(x),Dual)
    def frames(order):
        t=np.concatenate([np.arange(j*127,j*127+127)for j in order])
        A,a=np.linalg.qr(U[:,t])
        A*=np.sign(np.diag(a))
        C,b=np.linalg.qr(U[:,t[::-1]])
        C=(C*np.sign(np.diag(b)))[:,::-1]
        return A,C
    ac=[frames(order)for order in orders]
    def residual(ti):
        A,C=ac[ti]
        return F0-lift(A,D[ti,orders[ti]],C)
    W=np.zeros_like(F)
    for ti,u in enumerate(w):
        W+=u*residual(ti)
    # Shift every dual matrix by the same scalar, then recompute all inequalities.
    upper=max(np.linalg.eigvalsh(q.T@sym(W)@q)[-1] for q in V)
    shift=max(0.,upper)+1.e-13
    F0-=np.eye(len(F))*shift
    W=np.zeros_like(F)
    lower_sq=np.zeros(7)
    parts=[]
    for ti,u in enumerate(w):
        A,C=ac[ti]
        P=residual(ti)
        W+=u*P
        base=2.*(P*F).sum()-(P*P).sum()
        blocks=(A.T@(F-P)@C).reshape(9,127,9,127).transpose(0,2,1,3)
        below=sum(float((blocks[i,:i]**2).sum()) for i in range(9))
        diag=np.stack([blocks[k,k] for k in range(9)])
        s=np.linalg.svd(diag,compute_uv=False)
        tails=[float((s[:,j:]**2).sum()) for j in range(39,46)]
        lower_sq+=u*(base+below+np.array(tails))
        parts.append(dict(order=orders[ti].tolist(),weight=u,base=base,below=below,tail_sq=tails[c-39]))
    leakage=max(np.linalg.eigvalsh(q.T@sym(W)@q)[-1] for q in V)
    assert leakage<0
    result=float(np.sqrt(lower_sq[c-39]))
    print('bound',c,result,leakage,'time',time.perf_counter()-start,flush=True)
    rec=dict(c=c,parts=parts,cg=steps,compression_top=leakage,lower=result,
             all_caps={str(j):float(np.sqrt(max(0,u))) for j,u in enumerate(lower_sq,39)})
    with open(name+'.json','w') as f:json.dump(rec,f,indent=2)


three=[3,2,7,4,6,5,8,1,0]
def run_cap(c):
    name='tr'+str(c)
    if c==44:
        run_multi([order,one,three],[.25,.5,.25],360,44,name,tau=.182,sigma=.95,depth=16)
        certificate(name,500)
    elif c==41:
        run_multi([order,two,three],[.125,.375,.5],380,41,name,tau=.182,sigma=.95,depth=18)
        certificate(name,520)
    else:
        raise ValueError(c)

five=[5,6,2,8,7,1,0,3,4]
six=[3,2,7,5,8,0,4,1,6]
seven=[4,3,0,6,8,1,5,2,7]
eight=[4,0,1,8,6,7,2,3,5]
ten=[3,2,0,7,8,4,1,6,5]
many=[two,three,five,six,seven,eight]


def expand_41():
    run_multi([order,two,three,five],[.125,.375,.25,.25],155,41,'quad41',
              tau=.178,sigma=1.1,depth=10,init=np.load('tr41.npz')['B'])
    run_multi(many,[.28125,.15625,.21875,.15625,.125,.0625],120,41,'many41',
              tau=.18,sigma=1.3,depth=8,init='quad41',check_every=15)
    run_multi([*many,ten],[v/64 for v in (13,6,7,10,11,5,12)],195,41,'alt41',
              tau=.18,sigma=1.1,depth=12,init='many41',check_every=15)
    run_multi([*many,ten],[v/64 for v in (13,6,7,10,11,5,12)],135,41,'final41',
              tau=.18,sigma=1.1,depth=12,init='alt41',check_every=15)
    certificate('final41',765)


if __name__=='__main__':
    for c in map(int,sys.argv[1:] or (41,44)):
        run_cap(c)
        if c==41:expand_41()
