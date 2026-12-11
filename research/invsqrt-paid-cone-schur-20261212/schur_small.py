#!/usr/bin/env python3
"""DCE-first batched selection using all-angle projection risk (Schur complements)."""
import argparse,collections,ctypes,hashlib,json,math
from decimal import Decimal,localcontext
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
import kickmix as km
from cones import fixed_drop,paid,weights,PIN,U
S=2**24;GRID=1<<61;N=3133452
P=np.load('P.npy',mmap_mode='r'); E=np.load('err.npy'); T=np.load('tol.npy')
A=np.array([((v+U//2)%U)-U//2 for v in json.loads(Path('angles.json').read_text())],np.int64)
D=np.flatnonzero(A%GRID); idx={int(v):i for i,v in enumerate(D)}
raw=ctypes.CDLL(str(Path('apply.so').resolve()));raw.exact.argtypes=[ctypes.c_void_p]*3+[ctypes.c_int]*2

def bm(I,C):
    return ((P[np.ix_(C,I>>3)] >> (I&7).astype(np.uint8))&1).T
def exact(v):
    y=E.copy();v=np.ascontiguousarray(v,np.int64)
    raw.exact(y.ctypes.data,P.ctypes.data,v.ctypes.data,N,len(P))
    return y
def cost(k,p,m):
    return 34*(p+.25+k/4*(.56*math.log2(k/(math.pi*m/U))+5.3)) if m>0 else 1e99
def formula(L,delta,drop=True):
    with localcontext() as c:
        c.prec=100
        r=[];j=0
        for l in L:
            if l.startswith('Z_POW '):
                v=int(A[j]+delta[j])%U;j+=1
                if not v:continue
                _,q,*z=l.split();assert len(z)==1
                r.append(f'Z_POW {q} {Decimal(v)/(1<<63):f}')
            else:r.append(l)
        assert j==len(A)
        return fixed_drop(r) if drop else r
def choose(src,limit):
    data=json.loads(Path('cones.json').read_text())
    rows=data['rows']; unavoidable=data["structural_zero_drop_paid"]
    rng=np.random.default_rng(71302); M=int((T-abs(E)).min())
    I=np.unique(np.r_[rng.integers(0,N,7200),np.arange(0,N,3137),np.argpartition(T-abs(E),2600)[:2600]])
    X=bm(I,D).astype(float);g=T[I]-np.abs(E[I])
    rowweight=np.minimum(2.5,np.maximum(.04, M/np.maximum(g,4)))
    X*=np.sqrt(rowweight[:,None])
    G=X.T@X/len(I)
    diag=np.diag_indices_from(G); G[diag]+=0.0035
    K=cho_solve(cho_factor(G),np.eye(len(D)))
    def estimate(v):
        j=np.array([idx[int(a)] for a in sorted(v)],dtype=int)
        w=A[D[j]]/S
        vv=np.linalg.solve(K[np.ix_(j,j)],w)
        return math.sqrt(max(0.,float(w@vv)))
    def propose(v,save,k):
        loss=estimate(v)
        # Keep separate results for fixed-size, ratio, and cost-point queries.
        return dict(rotations=sorted(v),paid_saved_est=save,removed=len(v),cofactor_loss=loss,
                    net=(save+k*len(v))/(2.5+loss),gain=save+k*len(v))
    elem=[]
    for g in rows:
        if max(g['abs_ticks'])>=2**27:continue
        q=frozenset(g['rotations'])
        if len(q)>limit or any(v not in idx for v in q):continue
        marginal=g['paid_removed']-unavoidable
        if marginal>0:elem.append((q,marginal))
    elem=sorted(elem,key=lambda x:propose(*x,6.75)['net'],reverse=True)
    statistics=[propose(*z,6.75) for z in elem]
    # Greedy but multi-criteria: model correlated losses for each entire union.
    pool=elem[:100]
    trials={}
    for cap in (12,20,30,limit):
        for mix in (2.,6.75,13.):
            f=frozenset();save=0
            while len(f)<cap:
                ready=[]
                for q,bonus in pool:
                    v=f|q
                    if len(v)>cap or len(v)==len(f):continue
                    w=propose(v,save+bonus,mix)
                    ready.append((w['gain']-1.8*w['cofactor_loss'],w,q,bonus))
                if not ready:break
                _,r,q,bonus=max(ready,key=lambda x:x[0])
                f=f|q;save+=bonus
                r.update(cap=cap,mix=mix)
                trials[tuple(sorted(f))]=r
    L=str(src).splitlines();base=paid(L)
    for r in trials.values():
        f=np.zeros_like(A);q=np.array(r['rotations'],int);f[q]=-A[q]
        r['actual_structural_paid_saved']=base-paid(formula(L,f))
        r['objective_model']=(r['actual_structural_paid_saved']-unavoidable+6.75*r['removed'])/(2.5+r['cofactor_loss'])
    # Favor adequate size, but with one robust compact proposal as a control.
    V=sorted(trials.values(),key=lambda x:(-x['objective_model'],-x['actual_structural_paid_saved']))
    cand=[]
    for lo,hi in ((6,17),(17,27),(27,100)):
        z=[r for r in V if lo<=r['removed']<hi]
        if z:cand.append(z[0])
    return I,cand,statistics,V,len(elem)

def lp_fit(force,I,niter,out,case,L):
    v0=np.zeros_like(A);v0[np.array(force,int)]=-A[np.array(force,int)]
    err0=exact(v0);cols=np.setdiff1d(D,force);M0=int((T-abs(E)).min())
    b0=paid(L); baseline=cost(len(D),paid(fixed_drop(L)),M0); best=baseline; win=None
    hist=[]; th=2**25/S
    staticp=b0-paid(formula(L,v0))
    for j in range(niter):
        X=bm(I,cols).astype(float)
        z=linprog(np.r_[np.zeros(len(cols)),-1.],A_ub=csr_matrix(np.r_[np.c_[X,np.ones(len(I))],np.c_[-X,np.ones(len(I))]]),
            b_ub=np.r_[T[I]-err0[I],T[I]+err0[I]]/S,
            bounds=[(-th,th)]*len(cols)+[(None,None)],method='highs-ds')
        assert z.success
        v=v0.copy();v[cols]=np.rint(z.x[:-1]*S).astype(np.int64)
        slack=T-np.abs(exact(v));g=int(slack.min());u=int(z.x[-1]*S)
        q=int(np.count_nonzero((A+v)%GRID)); no=cost(q,b0-staticp,g)
        hist.append(dict(rows=len(I),margin=g,upper_margin=u,rotations=q,projected_cost=no if g>0 else None))
        print('LP',case,len(force),j,len(I),g,u,no,flush=True)
        if no<best:
            F=formula(L,v);pp=paid(F);nx=cost(q,pp,g)
            if nx<best:
                best=nx;win=dict(case=case,rotations=q,paid=pp,margin=g,calc_cost=nx)
                fn=out/f'cone_{case}.kmb';km.Circuit('\n'.join(F)+'\n').to_file(fn,format='kmb')
                win['sha256']=hashlib.sha256(fn.read_bytes()).hexdigest()
                (out/f'angle_delta_{case}.json').write_text(json.dumps(v.tolist())+'\n')
        (out/f'progress_{case}.json').write_text(json.dumps(dict(force=force,history=hist,best=win),indent=2)+'\n')
        if g>=u-1000 or cost(q,b0-staticp,u)>=baseline:break
        b=np.argpartition(slack,430)[:430];I=np.union1d(I,b[slack[b]<u-300])
    return win,hist

def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    a.out.mkdir(exist_ok=True,parents=True)
    c=km.Circuit.from_file(str(a.parent)); L=str(c).splitlines()
    I,C,S,V,ne=choose(c,a.limit)
    slack=T-np.abs(E)
    I=np.unique(np.r_[np.argpartition(slack,1900)[:1900],np.arange(0,N,3301),np.random.default_rng(411).integers(0,N,4300)])
    rec=dict(parent=PIN,panel_size=len(I),eligible_cones=ne,proposals=C,all_cones=S,
             model_candidates=V,trial_outcomes=[])
    p=a.out/'ranking.json';p.write_text(json.dumps(rec,indent=2)+'\n')
    print('proposals',C,flush=True)
    cases=range(len(C)) if a.case is None else [a.case]
    for i in cases:
        q=C[i];print('testing',i,q,flush=True)
        lp_fit(q['rotations'],I,a.iterations,a.out,i,L)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--limit',type=int,default=38);p.add_argument('--iterations',type=int,default=9);p.add_argument('--case',type=int);main(p.parse_args())
