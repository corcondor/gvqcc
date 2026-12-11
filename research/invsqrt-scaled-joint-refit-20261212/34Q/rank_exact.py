#!/usr/bin/env python3
"""Guided rational rank-revealing elimination; never accept a sampled relation."""
import argparse,json,math
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.linalg import qr,solve_triangular
from batch_joint import P,W,E,T,n,D,U,bm,emit,exact,score
def main(a):
    a.out.mkdir(exist_ok=True,parents=True)
    rng=np.random.default_rng(119)
    I=np.unique(np.r_[np.arange(0,n,951),np.arange(0,1024),rng.integers(0,n,8500),np.argpartition(T-np.abs(E),1600)[:1600]])
    idxs=np.arange(len(W)); Z=bm(I,idxs).astype(np.float64)
    q,r,p=qr(Z,mode='economic',pivoting=True)
    rank=int((np.abs(r.diagonal())>1e-8).sum())
    print("rank",rank,'of',len(p),len(I),flush=True)
    c=solve_triangular(r[:rank,:rank],r[:rank,rank:])
    rel=[]
    for k,j in enumerate(p[rank:]):
        idx=np.flatnonzero(abs(c[:,k])>1e-8)
        f=[Fraction(float(c[s,k])).limit_denominator(32) for s in idx]
        div=math.lcm(*(v.denominator for v in f))
        if div>4096:continue
        coeff=[(int(p[s]),int(v*div)) for s,v in zip(idx,f)]
        d=np.zeros(len(W),np.int64);d[j]=-div
        for s,w in coeff:d[s]=w
        # C++ exact bit-column sum on every legal input.
        if np.any(exact(d)!=E):continue
        rel.append((int(j),div,coeff))
    a.out.mkdir(exist_ok=True,parents=True)
    rec=dict(sample_rows=len(I),estimated_rank=rank,total=len(p),verified_real_relations=rel)
    Wnew=W.copy()
    for j,d,terms in rel:
        if Wnew[j]%d:continue
        mul=int(Wnew[j])//d
        for s,k in terms:Wnew[s]=(int(Wnew[s])+mul*k+(U>>1))%U-(U>>1)
        Wnew[j]=0
    R=int(np.count_nonzero(Wnew%(1<<61)))
    if R<len(D):
        dx=Wnew-W; assert np.array_equal(exact(dx),E)
        dest=a.out/f'rank_{R}.kmb';rec.update(sha256=emit(a.parent,dx,dest),rotations=R,cost=score(R,int((T-np.abs(E)).min())))
    (a.out/'rank.json').write_text(json.dumps(rec,indent=2)+'\n')
    print('verified',len(rel),'R',R,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
