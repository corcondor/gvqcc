"""C44 projected factor search with stepwise assignment-cycle corrections."""
import sys
import json
import numpy as np
from pathlib import Path
from scipy.optimize import minimize,linear_sum_assignment
from inspect_fit import inspect,verify
from fit import (assign,ho,G,level,norm,order0,T0,trans,V,D0,D,evaluate,
                 evaluate2,off,save44)
import variable
from variable import geom,baseH,Zmat,Ainv,prj
variable.target=3.914898005


def unpack(path):
    with np.load(path) as p:
        w=p['W'];a=p['H2_I']-w.sum(1)
    return np.concatenate([w,a[:,None]],axis=1)

def frame(ids):
    R=(Zmat.reshape(-1,76,76)@T0[:,ids]).reshape(len(Zmat),-1)
    i,j=np.triu_indices(len(ids),1)
    Z,sv,U=np.linalg.svd(R,full_matrices=True)
    cut=np.count_nonzero(sv>1e-11)
    assert cut==76*len(ids)-len(i)
    return Z[:,cut:]

def local(Q):
    Z0=Q.T@Zmat
    R0=Q.T@Ainv
    def geometry(v):
        H=baseH-(v@Z0).reshape(76,76)
        e,T,p=assign(H)
        s=np.sqrt(2*(variable.target-off-np.sum(abs(e)-e)))
        ds=-(Z0@(T*(1-np.sign(e))@T.T).ravel())/s
        h0=abs(e).sum()+.25*s*s
        dh=-Z0@(T*np.sign(e)@T.T).ravel()+.5*s*ds
        Y=V.T*e[order0]@V-H
        ve=np.empty(76);ve[order0]=(V@Y*V).sum(1)
        dc=Z0@(Y-T*ve@T.T).ravel()
        return norm(Y),dc,s,ds,h0,dh,p
    def projection(y,v,s):
        w=y[:,:127]
        a=y[:,127]
        scale=s/norm(a)
        a=a*scale
        av=a[:,None]
        av2=a[:,:,None]
        norm2=(av@av2)
        u=((v@R0).reshape(D0.shape)+D0-w@av2)/norm2
        Wp=w+u*av
        x=np.concatenate([Wp,av],axis=1)
        def adj(gt):
            G=gt[:,:127]
            wt=(G@av2)/norm2
            ga=gt[:,127]+(trans(u)@G-trans(wt)@(Wp+u*av))[:,0]
            gs=np.sum(ga*a)/s
            ga=(ga-a*gs/s)*scale
            return np.concatenate([G-wt*av,ga[:,None]],axis=1), R0@wt.ravel(),gs
        return x,adj
    return geometry,projection

def mo(y,d,framefun,c,n,eps,ridge=.004,astep=4,dstep=1.,mu=12.,goal=.01991):
    geometry,projection=framefun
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
        e1,de1,s,ds,h0,dh,p=geometry(v)
        x,adj=projection(q,v,s)
        f,g=evaluate2(x[:,:127])
        cost,grad=level(x,eps)
        grad[:,:127]+=c*g
        gx,gv,gs=adj(grad)
        excess=max(0,e1-goal)
        gv+=gs*ds+dh+(c*mu*excess/e1)*de1
        return c*(f-.0001+.5*mu*excess**2)+cost+h0-280,np.concatenate([pre(gx).ravel(),dstep*gv])
    k=0
    def trial(z):
        q,v=unpack(z)
        e1,_,s,_,_,_,p=geometry(v)
        x,_=projection(q,v,s);info=evaluate(x)[4]
        H=ho(x);e,T,p=assign(H)
        print(k,e1,norm(V.T*e[p]@V-H),info['e2'],info['le']*405*12367,norm(v),np.where(p!=order0)[0],flush=True)
        return x,v
    def cb(z):
        nonlocal k
        k+=1
        if k%40==0:trial(z)
    sol=minimize(obj,np.zeros(y.size+len(d)),jac=True,callback=cb,method='L-BFGS-B',options=dict(maxiter=n,maxcor=12,ftol=1.e-14,gtol=1.e-8))
    print(sol.message,flush=True)
    return trial(sol.x)

def margin(e,T,Z,delta=2.e-4):
    # Positive when a disjoint union of cycles beats the parent matching
    # after applying a per-edge safety margin to non-identity choices.
    U=V@T
    W=abs(U)
    ii=np.arange(76)
    W[ii,order0]-=delta
    _,p=linear_sum_assignment(-W)
    margin=(W[ii,p]-W[ii,order0]).sum()
    if margin<=0:
        return 0,np.zeros(len(Z))
    y=np.zeros_like(U)
    y[ii,p]+=np.sign(U[ii,p])
    y[ii,order0]-=np.sign(U[ii,order0])
    R=U.T@y
    L=e[None,:]-e[:,None]
    # The protected eigenvectors have zero derivative.
    bad=np.abs(L)<1.e-7
    S=np.divide(R,L,out=np.zeros_like(R),where=~bad)
    g=-Z@(T@S@T.T).ravel()
    return margin,g
def guarded(Q,weight=1.e-4,delta=2.e-4):
    Z0=Q.T@Zmat
    _,projection=local(Q)
    def geometry(v):
        H=baseH-(v@Z0).reshape(76,76)
        e,T,p=assign(H)
        s=np.sqrt(2*(variable.target-off-np.sum(abs(e)-e)))
        ds=-(Z0@(T*(1-np.sign(e))@T.T).ravel())/s
        h0=abs(e).sum()+.25*s*s
        dh=-Z0@(T*np.sign(e)@T.T).ravel()+.5*s*ds
        Y=V.T*e[order0]@V-H
        ve=np.empty(76);ve[order0]=(V@Y*V).sum(1)
        dc=Z0@(Y-T*ve@T.T).ravel()
        loss,gm=margin(e,T,Z0,delta)
        return norm(Y),dc,s,ds,h0+.5*weight*loss*loss,dh+weight*loss*gm,p
    return geometry,projection

def fitcycles(idx,ids,tag):
    Q=frame(ids)
    x=unpack('tight235.npz' if not idx else 'near236.npz')
    v=np.zeros(Q.shape[1])
    for j,(n,eps,ridge,goal,weight) in enumerate([(340,2.e-6,.008,.01988,120.),(410,6.e-7,.008,.01994,700.),(340,2.e-7,.004,.019957,1200.)]):
        c=((4.6e5,6.7e6),(4.35e5,5.95e6),(4.35e5,6.25e6))[j][idx]
        geom0=guarded(Q,weight,2.e-4)
        x,v=mo(x,v,geom0,c,n,eps,ridge,6,1.5,mu=24,goal=goal)
        np.savez('%s%d_%d'%(tag,idx,j),x=x,d=Q@v)
        save44(x,'cand%s%d_%d'%(tag,idx,j))

def loaded(path):
    y=np.load(path+'.npz')
    return y['x'],y['d']

def aligned(a,b,t):
    x0,d0=a
    x1,d1=b
    v=d0+t*(d1-d0)
    q=x0+t*(x1-x0)
    s=geom(v)[2]
    y=prj(q,v,s)[0]
    return y,v

def check(y,v):
    info=evaluate(y)[4]
    H=ho(y)
    e,T,p=assign(H)
    return dict(e1=norm(V.T*e[p]@V-H),e2=info['e2'],gap=info['gap'],lambda_eff=info['le'],
                estimate=info['le']*405*12367,changed=np.where(order0!=p)[0].tolist())

def boundary(a,b,cap):
    if check(*a)['estimate']>cap or check(*b)['estimate']<=cap: return None
    low,high=0.,1.
    for _ in range(28):
        t=(low+high)*.5
        y,v=aligned(a,b,t)
        if check(y,v)['estimate']<cap-1:
            low=t
        else: high=t
    y,v=aligned(a,b,low)
    return y,v,dict(t=low,**check(y,v))

def repair(y,v,ids=[60,61],goal=.019996,safety=3.e-6):
    B=frame(ids)
    Z=B.T@Zmat
    u=B.T@v
    for k in range(60):
        v=B@u
        e1,g,s,*_=geom(v,order0)
        H=baseH-(v@Zmat).reshape(76,76)
        e,T,p=assign(H)
        loss,gm=margin(e,T,Z,safety)
        if k<5 or k%10==0:
            x=prj(y,v,s)[0]
            print(k,loss,e1,np.where(p!=order0)[0],check(x,v))
        if loss<=0 and e1<goal+1.e-9:break
        du=np.zeros_like(u)
        if loss>0:
            du-=1.08*loss*gm/(gm@gm)
        ge=B.T@g/e1
        if e1+du@ge>goal:
            du-=(e1+du@ge-goal+1.e-7)*ge/(ge@ge)
        u+=du
    return prj(y,v,s)[0],v

def closepath(idx,name):
    x,d=loaded(name)
    cap=235000000+idx*1000000
    Z=local(np.eye(len(D)))
    points=[(x,d)]
    for j,(n,eps,ridge,c) in enumerate([(240,1.e-6,.009,(3.85e5,4.8e6)),(180,2.e-7,.004,(4.3e5,5.35e6))]):
        x,d=mo(x,d,Z,c[idx],n,eps,ridge,6,0.,mu=0.)
        print(name,j,check(x,d))
        points.append((x,d))
    record=[]
    best=.9
    for i,a in enumerate(points):
        for j,b in enumerate(points):
            r=boundary(a,b,cap)
            if r is None:continue
            x,d,info=r
            print('mix',i,j,info)
            record.append(dict(start=i,end=j,**info))
            if info['e2']<best and info['e1']<.02:
                best=info['e2']
                save44(x,'new'+name)
                np.savez('best'+name,x=x,d=d)
    Path('new'+name+'.json').write_text(json.dumps(record,indent=2)+'\n')

def rep(a):
    x,d=a
    y,v=repair(x,d,goal=.0199985,safety=4.e-6)
    return y,v

def run(idx):
    cap=235000000+idx*1000000
    primary=loaded('bestrm%d_2'%idx)
    x,d=primary
    Q=frame([60,61])
    v=Q.T@d
    points=[primary]
    rec=[]
    for j,(n,eps,ridge,w) in enumerate([(360,1.e-6,.006,12.),(300,3.e-7,.01,70.),(280,2.e-7,.004,20.)]):
        c=((4.6e5,6.5e6),(4.4e5,6.35e6),(4.65e5,5.55e6))[j][idx]
        geom0=guarded(Q,w,4.e-5)
        x,v=mo(x,v,geom0,c,n,eps,ridge,7,2.6,mu=28.,goal=.019972)
        y,d=rep((x,Q@v))
        x,v=y,Q.T@d
        points.append((y,d))
        info=check(y,d)
        print(idx,j,info,flush=True)
        np.savez('follow%d_%d'%(idx,j),x=y,d=d)
        rec.append(info)
    best=check(*primary)['e2']
    bestx=primary
    for i,a in enumerate(points):
        sample=check(*a)
        if sample['estimate'] < cap and sample['e1'] <.02 and sample['e2']<best:
            best=sample['e2']
            bestx=a
        for j,b in enumerate(points):
            c=boundary(a,b,cap)
            if c is None: continue
            x,d,info=c
            print('mix',i,j,info,flush=True)
            rec.append(dict(start=i,end=j,**info))
            if info['e2']<best and info['e1']<.02:
                best=info['e2']
                bestx=x,d
    x,d=bestx
    save44(x,'pick%d'%idx)
    np.savez('bp%d'%idx,x=x,d=d)
    print('pick',idx,check(*bestx))
    Path('follow%d.json'%idx).write_text(json.dumps(rec,indent=2)+'\n')

def inspect_paths(keys):
    src=Path('parent/submission.npz')
    base=verify.load_inputs(src)
    parent=dict(np.load(src,allow_pickle=False))
    records={}
    for path in keys:
        item=inspect(path,parent,base,True)
        p=unpack(path)
        H=ho(p)
        E,T,perm=assign(H)
        item['changes'] = np.where(perm!=order0)[0].tolist()
        item['spectral_drift']=np.linalg.norm((H-baseH)@T0[:,60:62])
        records[path]=item
    return records

def seven(idx,ids,tag):
    Q=frame(ids)
    x=unpack('tight235.npz' if not idx else 'near236.npz')
    v=np.zeros(Q.shape[1])
    tools=local(Q)
    for j,(n,eps,ridge,goal) in enumerate([(250,3.e-6,.006,.01988),(320,7.e-7,.008,.01994),(240,2.e-7,.003,.019962)]):
        c=((4.6e5,6.7e6),(4.35e5,5.95e6),(4.35e5,6.25e6))[j][idx]
        x,v=mo(x,v,tools,c,n,eps,ridge,6,1.5,mu=24,goal=goal)
        np.savez('%s%d_%d'%(tag,idx,j),x=x,d=Q@v)
        save44(x,'cand%s%d_%d'%(tag,idx,j))

def five(idx):
    Q=frame([18,19,59,60,61])
    x=unpack('tight235.npz' if not idx else 'near236.npz')
    v=np.zeros(Q.shape[1])
    tools=local(Q)
    for j,(n,eps,ridge,goal) in enumerate([(270,4.e-6,.006,.01987),(390,1.e-6,.007,.01994),(380,3.e-7,.004,.019955)]):
        c=(4.6e5,6.7e6)[idx]
        x,v=mo(x,v,tools,c,n,eps,ridge,6,1.5,mu=12,goal=goal)
        np.savez('m%d_%d'%(idx,j),x=x,d=Q@v)
        save44(x,'cand%d_%d'%(idx,j))


def prepare(idx):
    five(idx)
    name='m%d_2'%idx
    x,d=repair(*loaded(name))
    np.savez('r'+name,x=x,d=d)
    closepath(idx,'r'+name)

if __name__=='__main__':
    mode=sys.argv[1]
    idx=int(sys.argv[2]) if len(sys.argv)>2 else 0
    if mode=='prepare':
        prepare(idx)
    elif mode=='release':
        run(idx)
    elif mode=='seven':
        seven(idx,[18,19,59,60,61,62,63],'e')
    elif mode=='two':
        fitcycles(idx,[60,61],'g')
    elif mode=='evaluate':
        paths=['tight235.npz','near236.npz','cand0_2.npz','cand1_2.npz','newrm0_2.npz','newrm1_2.npz','cande1_2.npz','candg0_2.npz','pick0.npz']
        Path('scores.json').write_text(json.dumps(inspect_paths(paths),indent=2,allow_nan=False)+'\n')
    else:
        raise ValueError(mode)
