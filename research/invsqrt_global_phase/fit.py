#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""All-input cutting-plane fit and simultaneous Walsh column insertion.
Uses the actual #488 InvSqrt KMB, not a synthetic reciprocal model.
The final candidate is serialized and independently replayed.
"""
import collections, hashlib, importlib.util, json, math, random, sys
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parents[1]
sp=importlib.util.spec_from_file_location('audit492',ROOT/'q36_walsh_dual/audit.py')
aud=importlib.util.module_from_spec(sp);sp.loader.exec_module(aud)
mod=aud.mod;M=3133452;U=(1<<64)-1;Q128=1<<128;UNIT=1<<64;SCALE=1e9
def restore():
    c=mod.cross
    official=c.reconstruct(c.lzma.decompress(c.base64.b64decode(c.DONOR_B64,validate=True)))
    orig=c.fuse(official);base=c.pr469.prune(orig);raw,_=c.merge(orig,base,"469")
    parent,_=mod.emit(raw);assert mod.sha(parent)==aud.EXPECTED
    return parent

def unpack(a,n):return aud.unpack(a,n)
def parity(x,m):return aud.parity(x,m)
def signed(a):return (a+(1<<127))%Q128-(1<<127)
def cst(raw,margin):
    h,_,rows=mod.read(raw);D,g,_=mod.guards(rows,h[3]);rot=Fraction(0);t=Fraction(0)
    for r,p in zip(rows,g):
        if r[0]&127!=19:continue
        a=int.from_bytes(r[4],'little');pr=D.prob(p)
        if a%(1<<125):rot+=pr
        elif a%(1<<126):t+=pr
    paid=mod.expected(D,g,rows);n=float(rot)
    eps=math.pi*margin/UNIT/n if n else None
    cost=h[2]*(float(paid)+(float(t)+(n*(.56*math.log2(1/eps)+5.3) if n else 0))/4)
    return dict(cost=cost,width=h[2],expected_paid=str(paid),rotations=str(rot),t_base=str(t),margin_units=int(margin),rotation_eps=eps)

def emit(raw,J,A,delta,extra=(),snap=None):
    h,regs,rows=mod.read(raw);B=A.copy()
    for i,j in enumerate(J):
        if snap is not None and i==snap[0]:B[j]=snap[1]
        else:B[j]=(A[j]+int(round(float(delta[i])*SCALE))*UNIT)%Q128
    rr=[];idx=0
    for r in rows:
        if r[0]&127==19:
            a=B[idx];idx+=1
            if a==0:continue
            r=(*r[:4],a.to_bytes(16,'little'))
        rr.append(r)
    pre=[]
    for k,m in enumerate(extra):
        a=(int(round(float(delta[len(J)+k])*SCALE))*UNIT)%Q128
        if a==0:continue
        wires=[j for j in range(22) if m>>j&1];t=wires[-1]
        cs=[(33,(j,t),None,None,None) for j in wires[:-1]]
        pre+=cs+[(19,(t,),None,None,a.to_bytes(16,'little'))]+cs[::-1]
    return mod.write(h,regs,pre+rr)

def evaluate(raw,seed=918223):
    h,_,rows=mod.read(raw);minmargin=1<<64;errors=0;paid=0;worst=0.
    for a in range(1,M+1,262144):
        x=np.arange(a,min(a+262144,M+1),dtype=np.uint32);n=len(x)
        bad,phase,rot,count=mod.cross.test.__globals__['run'](rows,x,seed+a,h[3]);assert bad==0
        hi=unpack(phase,n)<<np.uint64(63);lo=np.zeros(n,np.uint64)
        for ang,v in rot:
            z=unpack(v,n);v=int.from_bytes(ang,'little')
            s=lo+z*np.uint64(v&U);hi+=z*np.uint64(v>>64)+(s<lo).astype(np.uint64);lo=s
        val=hi+(lo>=np.uint64(1<<63)).astype(np.uint64)
        rs=[math.isqrt((1<<130)//int(j)) for j in x]
        target=np.array([((r+1)>>1)&U for r in rs],np.uint64)
        tol=np.array([r>>25 for r in rs],np.int64);err=(val-target).view(np.int64)
        diff=tol-np.abs(err);minmargin=min(minmargin,int(diff.min()));errors+=int(np.count_nonzero(diff<0));paid+=count
        worst=max(worst,float((np.abs(err)/tol).max()))
    return dict(shots=M,seed=seed,errors=errors,margin_units=minmargin,mean_paid=paid/M,worst_ratio=worst)

class GlobalLP:
    def __init__(self,p,e,t,J):
        self.p=p;self.e=e.astype(float)/SCALE;self.t=t.astype(float)/SCALE;self.J=np.array(J,np.uint64)
        self.x=np.arange(1,len(p)+1,dtype=np.uint32)
        margin=self.t-np.abs(self.e)
        self.pool=np.unique(np.r_[np.argpartition(margin,4095)[:4096],np.arange(8192),np.arange(0,len(p),257)])
    def cols(self,idx,masks):
        X=((self.p[idx,None]>>self.J)&1).astype(float)
        return np.c_[X,*[parity(self.x[idx],m) for m in masks]] if masks else X
    def solve_panel(self,idx,masks=(),snap=None):
        X=self.cols(idx,masks);n,d=X.shape
        B=np.r_[self.t[idx]-self.e[idx],self.t[idx]+self.e[idx]]
        H=np.r_[np.c_[X,np.ones(n)],np.c_[-X,np.ones(n)]]
        bounds=[(None,None)]*(d+1)
        if snap is not None:bounds[snap[0]]=(snap[1],snap[1])
        return linprog(np.r_[np.zeros(d),-1.],A_ub=H,b_ub=B,bounds=bounds,method='highs')
    def certify(self,params,masks=(),snap=None,iterations=22):
        idx=self.pool.copy()
        for k in range(iterations):
            r=self.solve_panel(idx,masks,snap)
            if not r.success:return dict(status='lp_fail',message=r.message,iterations=k+1)
            upper=float(r.x[-1])
            # Numerical negative margin is a rejection of this local fit,
            # not a global impossibility proof over wrapped angle space.
            if upper<=0:return dict(status='panel_infeasible',upper_margin=upper,iterations=k+1)
            sl=np.empty(len(self.p),float)
            for a in range(0,len(sl),131072):
                j=np.arange(a,min(a+131072,len(sl)));v=self.cols(j,masks)@r.x[:-1]
                sl[j]=self.t[j]-np.abs(self.e[j]+v)
            lower=float(sl.min())
            if lower>=upper-1e-7 or k==iterations-1:
                return dict(status='solved',lower_margin=lower,upper_margin=upper,iterations=k+1,
                            active=len(idx),delta=r.x[:-1].tolist())
            bad=np.argpartition(sl,511)[:512]
            idx=np.unique(np.r_[idx,bad])
        raise AssertionError('unreachable')

def main():
    parent=restore();Path('phase_parent.kmb').write_bytes(parent)
    A,P,E,T,_=aud.collect(parent)
    J=[i for i,a in enumerate(A) if a%(1<<125)];assert len(J)==33
    G=GlobalLP(P,E,T,J);base=cst(parent,int((T-np.abs(E)).min()));results=[];best=parent;bestcost=base['cost'];bestname='parent'
    def run(name,masks=(),snap=None,fit=None):
        nonlocal best,bestcost,bestname
        sfit=None if snap is None else (snap[0],signed(snap[1]-A[J[snap[0]]])/UNIT/SCALE)
        fit=G.certify(None,masks,sfit) if fit is None else fit
        rec=dict(name=name,masks=list(masks),snap=snap,fit={k:v for k,v in fit.items() if k!='delta'})
        if fit.get('status')=='solved' and fit.get('lower_margin',-1)>0:
            d=emit(parent,J,A,fit['delta'],masks,snap)
            # A full integer replay of the actual serialized circuit is
            # mandatory before a candidate is counted as an improvement.
            v=evaluate(d)
            rec['replay']=v;rec['sha256']=mod.sha(d)
            if v['errors']==0 and v['margin_units']>0:
                cost=cst(d,v['margin_units']);rec['actual_domain_cost']=cost
                Path(name+'.kmb').write_bytes(d)
                if cost['cost']<bestcost-1e-7:
                    # Independent measurement history on every valid x.
                    v2=evaluate(d,331327);rec['independent']=v2
                    if v2['errors']==0 and v2['margin_units']>0:
                        cost=cst(d,min(v['margin_units'],v2['margin_units']))
                        if cost['cost']<bestcost:
                            best,bestcost,bestname=d,cost['cost'],name
                            rec['admitted_research']=True
        results.append(rec);print('PHASE_EXPERIMENT',json.dumps(rec),flush=True)
        Path('phase_receipt.json').write_text(json.dumps(dict(base=base,results=results,best=bestname,bestcost=bestcost),indent=2))
    run('global_refit')
    # All 33 single-angle snaps to nearest exact dyadic T/Clifford lattice.
    snaps=[]
    for j,i in enumerate(J):
        step=1<<125;u=((A[i]+step//2)//step*step)%Q128
        snaps.append((j,u))
    for j,u in snaps:
        sfit=(j,signed(u-A[J[j]])/UNIT/SCALE)
        r=G.solve_panel(G.pool,(),sfit)
        if not r.success or r.x[-1]<=0:
            run('snap_%02d'%j,snap=(j,u),fit=dict(status='panel_reject',upper_margin=float(r.x[-1]) if r.success else None))
        else:run('snap_%02d'%j,snap=(j,u))
    # Joint insertion of TWO and THREE input parities, not greedy one-column
    # admission. Every parity is computed in-place in an input line and undone.
    r=G.solve_panel(G.pool)
    w=np.zeros(1<<22);z=r.ineqlin.marginals;n=len(G.pool)
    w[G.x[G.pool]]=z[:n]-z[n:];aud.fwht(w);price=np.abs((w[0]-w)/2);price[0]=0
    top=sorted(map(int,np.argpartition(price,-24)[-24:]),key=lambda m:price[m],reverse=True)
    import itertools
    pairs=[]
    for a,b in itertools.combinations(top[:12],2):
        r=G.solve_panel(G.pool,(a,b))
        if r.success:pairs.append((float(r.x[-1]),(a,b)))
    pairs.sort(reverse=True)
    triples=[]
    for _,p in pairs[:6]:
        for m in top[:12]:
            if m in p:continue
            ms=tuple(sorted((*p,m)));r=G.solve_panel(G.pool,ms)
            if r.success:triples.append((float(r.x[-1]),ms))
    triples.sort(reverse=True)
    for k,(_,ms) in enumerate(pairs[:4]):run('pair_%d'%k,ms)
    for k,(_,ms) in enumerate(list(dict.fromkeys(triples))[:4]):run('triple_%d'%k,ms)
    Path('phase_candidate.kmb').write_bytes(best)
    receipt=dict(parent=aud.EXPECTED,base=base,results=results,pair_panel_trials=len(pairs),
                 triple_panel_trials=len(triples),best=bestname,bestcost=bestcost,
                 candidate=mod.sha(best),positive=bestcost<base['cost']-1e-7,official=False)
    Path('phase_receipt.json').write_text(json.dumps(receipt,indent=2))
    print('PHASE_FINAL',json.dumps({k:v for k,v in receipt.items() if k!='results'}),flush=True)
if __name__=='__main__':main()
