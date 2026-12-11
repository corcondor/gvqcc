#!/usr/bin/env python3
"""All-angle cutting planes with simultaneous deletions and exact integer replay."""
from argparse import ArgumentParser
from decimal import Decimal,localcontext
from pathlib import Path
import ctypes,hashlib,json,math
import numpy as np
import kickmix as km
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
U=1<<64;GRID=1<<61; SCALE=2**24; n=3133452
PIN='732bf2646204a6b21e34ae2faf557b53350aec6b3755e2232b5ae197fa714b35'
P=np.load('P.npy',mmap_mode='r')
W=np.array([((int(w)+U//2)%U)-U//2 for w in json.loads(Path('angles.json').read_text())],np.int64)
T=np.load('tol.npy'); E=np.load('err.npy')
D=np.r_[np.flatnonzero(W%GRID)].astype(int)
raw=ctypes.CDLL(str(Path('apply.so').resolve()))
raw.exact.argtypes=[ctypes.c_void_p]*3+[ctypes.c_int]*2
def exact(v):
    X=E.copy();v=np.ascontiguousarray(v,dtype=np.int64)
    raw.exact(X.ctypes.data,P.ctypes.data,v.ctypes.data,n,len(P))
    return X
def bm(I,columns):
    return ((P[np.ix_(columns,I>>3)] >> (I&7).astype(np.uint8))&1).T
def slim(force,I,delta0,m=0,niter=22):
    cols=np.setdiff1d(D,np.array(force,dtype=int));offset=delta0.copy()
    offset[np.array(force,int)]=-W[np.array(force,int)]
    # Free angles are expressed as new deltas from offset, already fixed removals are exact.
    base=exact(offset)
    lim=2**25/SCALE
    tries=[]
    for k in range(niter):
        M=bm(I,cols).astype(np.float64)
        A=csr_matrix(np.r_[np.c_[M,np.ones(len(I))],np.c_[-M,np.ones(len(I))]])
        sol=linprog(np.r_[np.zeros(len(cols)),-1.],A_ub=A,b_ub=np.r_[T[I]-base[I],T[I]+base[I]]/SCALE,
            bounds=[(-lim,lim)]*len(cols)+[(None,None)] ,method='highs-ds')
        assert sol.success,sol.message
        up=int(sol.x[-1]*SCALE)
        v=offset.copy();v[cols]+=np.rint(sol.x[:-1]*SCALE).astype(np.int64)
        err=exact(v); slack=T-np.abs(err);g=int(slack.min()); tries.append((k,len(I),g,up))
        print('fit',len(force),k,len(I),g,up,flush=True)
        if up<m or g>=up-1000:break
        bad=np.argpartition(slack,480)[:480]
        I=np.union1d(I,bad[slack[bad]<up-200])
    return v,g,I,tries

def emit(src,delta,dst):
    c=km.Circuit.from_file(str(src));lines=[];i=0
    with localcontext() as ctx:
        ctx.prec=100
        for l in str(c).splitlines():
            if l.startswith('Z_POW '):
                val=int(W[i]+delta[i])%U;i+=1
                if not val:continue
                _,q,*z=l.split();assert len(z)==1
                l=f'Z_POW {q} {Decimal(val)/Decimal(1<<63):f}'
            lines.append(l)
    assert i==len(W)
    c=km.Circuit('\n'.join(lines)+'\n');c.to_file(dst,format='kmb')
    return hashlib.sha256(dst.read_bytes()).hexdigest()
def score(r,margin):
    if margin<=0:return float('inf')
    return 34*(3463+.25+(r/4)*(0.56*math.log2(r/(math.pi*margin/U))+5.3))
def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    a.out.mkdir(exist_ok=True,parents=True)
    I=np.unique(np.r_[np.argpartition(T-np.abs(E),1300)[:1300],np.arange(0,n,1937),np.random.default_rng(17).integers(0,n,2800)])
    g0=int((T-np.abs(E)).min()); B=score(len(D),g0)
    # Deterministic batches ranked by magnitude times maximum proximity to an
    # active facet. Reoptimize all remaining precision angles in each batch.
    ix=np.argpartition(T-np.abs(E),3500)[:3500]
    affects=bm(ix,D)
    margin=T[ix]-np.abs(E[ix])
    w=np.abs(W[D]).astype(float)*(.06+np.sqrt(np.mean(affects*np.exp(-(margin-g0)/2**26)[:,None],axis=0)))
    rank=D[np.argsort(w)]
    state=np.zeros_like(W);forced=[];obs=[]
    floor=max(1,int(g0*.6));best=B
    tasks=[36,30,24,12,6]
    for target in tasks:
        if len(forced)>=a.goal:break
        # Re-rank using current |angle|, keep the danger component original.
        sig=np.abs(W[D]+state[D]).astype(float)*(.06+np.sqrt(np.mean(affects*np.exp(-(margin-g0)/2**26)[:,None],axis=0)))
        avail=[int(x) for x in D[np.argsort(sig)] if x not in forced]
        proposal=forced+avail[:target]
        v,g,k,tr=slim(proposal,I,state,m=floor,niter=a.iterations)
        q=int(np.count_nonzero((W+v)%GRID));value=score(q,g)
        row=dict(target=target,forced=proposal,margin=g,rotations=q,estimated_cost=value if g>0 else None,iterations=tr)
        if g>0 and value<best:
            forced=proposal;state=v;best=value;I=np.union1d(I,k)
            f=a.out/f'candidate_{q}.kmb';row['candidate']=f.name;row['sha256']=emit(a.parent,v,f)
            (a.out/f'delta_{q}.json').write_text(json.dumps(v.tolist())+'\n')
        obs.append(row)
        (a.out/'batch.json').write_text(json.dumps(dict(baseline=B,baseline_margin=g0,baseline_rotations=len(D),rows=obs),indent=2)+'\n')
        print('batch',row,flush=True)
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--iterations',type=int,default=14);p.add_argument('--goal',type=int,default=60);main(p.parse_args())
