"""Constrained variational descent with analytic derivatives of the assignment margin.

The one-body level and the near-tied assignment are two differentiable constraints
within a cell of the Hungarian assignment. We solve both by a two-coordinate
normal retraction and verify the full Hungarian solution on every accepted step.
"""
from pathlib import Path
import argparse,json
import numpy as np
import scipy.linalg as la
from scipy.optimize import linear_sum_assignment
from variational import Model,Chart,I,J,S,pack,norm

def closest_swap(overlap,perm):
    alternatives=overlap[:,perm]
    diagonal=np.diag(alternatives)
    margin=diagonal[:,None]+diagonal[None,:]-alternatives-alternatives.T
    margin[np.tril_indices(len(perm))]=np.inf
    return tuple(map(int,np.unravel_index(margin.argmin(),margin.shape)))

class Cell:
    def __init__(self,M,source):
        self.M=M
        _,_,_,overlap=self.spectrum(*source)
        self.p=linear_sum_assignment(-abs(overlap))[1];self.rows=closest_swap(abs(overlap),self.p)
        self.q=self.p.copy();i,j=self.rows;self.q[[i,j]]=self.p[[j,i]]
    def spectrum(self,y,d):
        m=self.M;h=m.h0-m.flat@(y@d[...,None]).ravel()
        H=np.empty((76,76));H[I,J]=h/S;H[J,I]=H[I,J]
        ev,V=la.eigh(H,check_finite=False)
        return h,ev,V,m.u[:76]@V
    def constraints(self,chart,vec):
        y,d=chart.decode(vec);m=self.M;p,q=self.p,self.q
        h,ev,V,U=self.spectrum(y,d);e=h-m.P1@ev[p]
        normal=2*(e-pack(V[:,p].T)@(m.P1.T@e))
        W=np.zeros_like(V)
        wall=0.
        for i in self.rows:
            for j,sign in ((p[i],1),(q[i],-1)):
                wall+=sign*abs(U[i,j])
                W[:,j]+=sign*np.sign(U[i,j])*m.u[i]
        den=ev[None,:]-ev[:,None];np.fill_diagonal(den,np.inf)
        T=(V.T@W)/den;grad=V@((T+T.T)*.5)@V.T
        gh=[normal,grad[I,J]*S]
        jac=[]
        for g in gh:
            z=(m.flat.T@g).reshape(m.r,m.b)
            jac.append(chart.grad(-z[:,:,None]*d[:,None,:],-(y.transpose(0,2,1)@z[...,None])[...,0]))
        perm=linear_sum_assignment(-abs(U))[1]
        gap=m.const+np.sum(abs(ev)-ev)+.5*np.sum(d*d)
        return np.array([e@e,wall]),np.asarray(jac),np.array_equal(p,perm),float(gap)

def two_loop(g,pairs):
    r=g.copy();alpha=[]
    for dx,dg,inverse in reversed(pairs):
        v=inverse*(dx@r);r-=v*dg;alpha.append(v)
    if pairs:
        x,dg,_=pairs[-1];r*=np.clip((x@dg)/(dg@dg),1e-4,1e6)
    for (dx,dg,inv),a in zip(pairs,reversed(alpha)):
        r+=dx*(a-inv*(dg@r))
    return r

def optimize(M,y,d,cap,margin,out,maxiter):
    cell=Cell(M,(y,d));chart=Chart(M,y,d)
    v=np.zeros(y.size+d.size);target=np.array([(cap/1000)**2,margin])
    history=[];pairs=[]
    out.mkdir(exist_ok=True,parents=True)
    def retract(v):
        for _ in range(12):
            val,jac,legal,gap=cell.constraints(chart,v)
            scale=np.linalg.norm(jac,axis=1);A=jac/scale[:,None];r=(val-target)/scale
            if abs(val[0]-target[0])<2e-15 and abs(val[1]-target[1])<2e-10:
                return (v,jac,gap,val) if legal and gap>3.914899 else None
            correction=A.T@la.solve(A@A.T,r,assume_a='pos')
            if norm(correction)>.075:return None
            v=v-correction
        return None
    def project(g,jac):
        A=jac/np.linalg.norm(jac,axis=1)[:,None]
        return g-A.T@la.solve(A@A.T,A@g,assume_a='pos')
    x=retract(v)
    if x is None:return None
    v,jac,gap,val=x
    def cost(v,jac):
        yy,dd=chart.decode(v);f,g=M.two(yy);fg=chart.grad(g,0*dd)
        return f,project(fg,jac)
    f,g=cost(v,jac)
    for it in range(maxiter+1):
        if it%20==0 or it==maxiter:
            entry=dict(it=it,e1_mha=np.sqrt(val[0])*1000,e2_mha=np.sqrt(f)*1000,margin=val[1],gap=gap,gradient=norm(g))
            history.append(entry);(out/'history.json').write_text(json.dumps(history,indent=2));M.save(out/'submission.npz',*chart.decode(v)); print(entry,flush=True)
        if it==maxiter or norm(g)<2e-12:break
        direction=-project(two_loop(g,pairs),jac)
        if not pairs:direction*=100.
        if g@direction>=0:direction=-g*100.;pairs.clear()
        size=norm(direction)
        if size>.02:direction*=.02/size
        progress=False
        for k in range(20):
            step=2.**-k;trial=retract(v+step*direction)
            if trial is None:continue
            vn,jn,gn,vln=trial;fn,grad=cost(vn,jn)
            if fn<f and fn<=f+min(0.,.0001*step*(g@direction)):
                dx=vn-v;dg=grad-g;curv=dx@dg
                if curv>1e-16*norm(dx)*norm(dg):
                    pairs.append((dx,dg,1./curv))
                    if len(pairs)>20:pairs.pop(0)
                v,jac,gap,val,f,g=vn,jn,gn,vln,fn,grad;progress=True;break
        if not progress:
            if pairs:pairs.clear();continue
            break
    M.save(out/'submission.npz',*chart.decode(v))
    (out/'final.json').write_text(json.dumps(dict(e1_mha=np.sqrt(val[0])*1000,e2_mha=np.sqrt(f)*1000,margin=val[1],gap=gap,iterations=it,rows=cell.rows,gradient=norm(g)),indent=2))
    return chart.decode(v)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('ref',type=Path);p.add_argument('out',type=Path);p.add_argument('--caps',type=float,nargs='+',default=[19.9999999]);p.add_argument('--margin',type=float,default=2e-7);p.add_argument('--iterations',type=int,default=220);p.add_argument('--start',type=Path)
    a=p.parse_args();M=Model(a.parent,a.ref)
    from variational import load_seed
    y,d=load_seed(M,a.start) if a.start else (M.Y,M.d)
    for cap in a.caps:
        res=optimize(M,y,d,cap,a.margin,a.out/str(cap),a.iterations)
        if res is None:raise RuntimeError('Initial level and assignment wall intersection is outside the chart.')
        y,d=res
