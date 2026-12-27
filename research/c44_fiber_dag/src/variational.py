"""Variations of the two-body Gram fit on an exact one-body error level set."""
import argparse
import os
import json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.optimize import linear_sum_assignment, minimize, brentq
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

I,J=np.tril_indices(76)
S=np.where(I==J,1.,np.sqrt(2.))
def pack(u):
    return ((u[:,I]*u[:,J])*S).T.copy()
def norm(x):
    return np.linalg.norm(x.ravel())

class Model:
    def __init__(self, source, reference):
        self.z=dict(np.load(source))
        w=self.z['W']
        self.r,self.b,self.c=w.shape
        self.u=reconstruct_u_vectors(self.z['angle_words']/(1 << (int(os.environ.get('ANGLE_BETA','7'))-1)),self.z['tree_edges'])
        self.P1=pack(self.u[:76])
        atoms=self.u[76:].reshape(self.r,self.b,76)
        self.Q,self.L=map(np.array,zip(*[la.qr(pack(a),mode='economic') for a in atoms]))
        self.flat=np.concatenate(list(self.Q),axis=1)
        gram=self.flat.T@self.flat
        self.K=gram.reshape(self.r,self.b,self.r,self.b).transpose(0,2,1,3).copy()
        self.kt=self.K.transpose(0,1,3,2)
        ref=np.load(reference)
        self.h0=ref['h0']
        self.const=float(ref['const'])
        self.Y=self.L@w
        self.d=self.z['H2_I']-w.sum(1)
        x=np.concatenate(list(self.Q@self.Y),axis=1)
        residual=x@x.T-ref['F']
        self.f0=float(np.sum(residual*residual))
        self.G0=(self.Q.transpose(0,2,1)@residual)@self.Q
        self.ny=self.Y.size
        self.c0=self.Y@self.Y.transpose(0,2,1)
        self.reference=reference

    def two(self,y):
        dy=y-self.Y
        cross=dy@self.Y.transpose(0,2,1)
        dc=cross+cross.transpose(0,2,1)+dy@dy.transpose(0,2,1)
        m=np.sum((self.K@dc[None])@self.kt,axis=1)
        f=self.f0+np.sum((2*self.G0+m)*dc)
        return float(f),4*(self.G0+m)@y

    def one(self,y,d):
        h=self.h0-self.flat@(y@d[...,None]).ravel()
        H=np.empty((76,76));H[I,J]=h/S;H[J,I]=H[I,J]
        e,V=la.eigh(H,check_finite=False)
        _,ix=linear_sum_assignment(-np.abs(self.u[:76]@V))
        residual=h-self.P1@e[ix]
        gs=2*(residual-pack(V[:,ix].T)@(self.P1.T@residual))
        a=(self.flat.T@gs).reshape(self.r,self.b)
        g_y=-a[:,:,None]*d[:,None,:]
        g_d=-(y.transpose(0,2,1)@a[...,None])[...,0]
        gap=self.const+sum(abs(e)-e)+.5*np.sum(d*d)
        return float(residual@residual),g_y,g_d,float(gap)

    def save(self,out,y,d):
        w=np.array([la.solve_triangular(l,a) for l,a in zip(self.L,y)])
        np.savez_compressed(out,**dict(self.z,W=w,H2_I=w.sum(1)+d))

class Chart:
    def __init__(self,mod,y,d):
        self.mod=mod;self.y=y;self.d=d; rs=[]; ds=[]
        for a in y:
            ev,V=la.eigh(a.T@a)
            inv=(V*(1/np.sqrt(np.maximum(ev,1e-7))))@V.T
            rs.append(inv*.02);ds.append(inv*.12)
        self.right=np.asarray(rs);self.dscale=np.asarray(ds)
    def decode(self,v):
        y=self.y+v[:self.mod.ny].reshape(self.y.shape)@self.right
        d=self.d+(self.dscale@v[self.mod.ny:].reshape(self.d.shape)[...,None])[...,0]
        return y,d
    def grad(self,y,d):
        return np.r_[(y@self.right).ravel(),(self.dscale@d[...,None])[...,0].ravel()]

def constrained(M,y,d,cap,out,cycles,iters):
    target=(cap/1000)**2
    history=[];last=None
    out.mkdir(exist_ok=True,parents=True)
    for stage in range(cycles):
        chart=Chart(M,y,d)
        v0=np.zeros(y.size+d.size)
        _,a,b,_=M.one(y,d)
        normal=chart.grad(a,b);normal/=norm(normal)
        def state(v,t):
            yy,dd=chart.decode(v+t*normal);s,a,b,gap=M.one(yy,dd)
            return yy,dd,s,chart.grad(a,b),gap
        # Remove the scalar normal coordinate by solving the measured constraint.
        # Far line-search trials are reduced by using a local quadratic penalty.
        def point(v):
            t=0.
            for k in range(14):
                yy,dd,s,g1,gap=state(v,t);err=s-target;der=g1@normal
                if abs(err)<5e-16:return yy,dd,s,g1,gap,t
                if der<=1e-12:break
                t-=np.clip(err/der,-.25,.25)
            return yy,dd,s,g1,gap,None
        def fun(v):
            yy,dd,s,g1,_,t=point(v)
            if t is None:
                yy,dd,s,g1,_=state(v,0.)
                f,gy=M.two(yy);g2=chart.grad(gy,np.zeros_like(dd))
                err=s-target
                return (f+1e5*err**2)*1e6,(g2+2e5*err*g1)*1e6
            f,gy=M.two(yy);g2=chart.grad(gy,np.zeros_like(dd));alpha=(g2@normal)/(g1@normal)
            return f*1e6,(g2-alpha*g1)*1e6
        # Limit chart travel to keep the nearest level-set root well defined.
        opt=minimize(fun,v0,jac=True,method='L-BFGS-B',
                     options=dict(maxiter=iters,maxcor=18,maxls=35,ftol=1e-15,gtol=1e-10))
        yy,dd,s,g1,gap,t=point(opt.x)
        if t is None or gap<=3.914898:break
        f,gy=M.two(yy);g2=chart.grad(gy,np.zeros_like(dd))
        mu=-g2@g1/(g1@g1)
        rec=dict(stage=stage,iterations=opt.nit,evaluations=opt.nfev,e1_mha=1000*np.sqrt(s),
                 e2_mha=1000*np.sqrt(f),gap=gap,multiplier=mu,local_slope=-mu*np.sqrt(s/f),
                 projected_norm=norm(g2+mu*g1),termination=opt.message)
        if last is not None and f>last+5e-16:break
        history.append(rec);print(rec,flush=True);M.save(out/'submission.npz',yy,dd)
        (out/'history.json').write_text(json.dumps(history,indent=2))
        y,d=yy,dd
        if last is not None and last-f<2e-19:break
        last=f
    return y,d

def scalar(M,y,d,weight,out,iters):
    chart=Chart(M,y,d);v0=np.zeros(y.size+d.size)
    def fun(v):
        yy,dd=chart.decode(v);s,a,b,_=M.one(yy,dd);f,g=M.two(yy)
        return 1e5*(f+weight*s),1e5*chart.grad(g+weight*a,weight*b)
    opt=minimize(fun,v0,jac=True,method='L-BFGS-B',options=dict(maxiter=iters,maxcor=16,maxls=32,ftol=1e-15,gtol=1e-11))
    y,d=chart.decode(opt.x);f,_=M.two(y);s,_,_,gap=M.one(y,d);out.mkdir(exist_ok=True,parents=True)
    print('scalar',weight,opt.nit,np.sqrt(s)*1000,np.sqrt(f)*1000,gap,flush=True)
    M.save(out/'submission.npz',y,d)
    return y,d

def load_seed(M,path):
    z=np.load(path)
    if not np.array_equal(M.z['angle_words'],z['angle_words']) or not np.array_equal(M.z['tree_edges'],z['tree_edges']):raise ValueError('seed dictionary mismatch')
    Y=M.L@z['W'];d=z['H2_I']-z['W'].sum(1)
    return Y,d

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('seed',type=Path);p.add_argument('reference',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--cap',type=float,nargs='+',default=[19.9999999]);p.add_argument('--cycles',type=int,default=3);p.add_argument('--iterations',type=int,default=120);p.add_argument('--start',type=Path)
    p.add_argument('--weight',type=float);p.add_argument('--truncate45',action='store_true')
    a=p.parse_args();M=Model(a.seed,a.reference);y,d=(load_seed(M,a.start) if a.start else (M.Y,M.d))
    if a.truncate45:
        yy=[];dd=[]
        for v,h in zip(y,d):
            _,_,vh=la.svd(v,full_matrices=False);v44=vh[:44].T
            yy.append(v@v44);dd.append(h@v44)
        y=np.array(yy);d=np.array(dd)
    if a.weight is not None:y,d=scalar(M,y,d,a.weight,a.out/'scalar',a.iterations)
    for cap in a.cap:y,d=constrained(M,y,d,cap,a.out/str(cap),a.cycles,a.iterations)
