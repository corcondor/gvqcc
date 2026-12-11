#!/usr/bin/env python3
"""Exact kernel of all care-preserving multi-clause widening on the live state."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json,time
import numpy as np
from care_syndrome import load_inputs,quot,syndrome

def kernel(S,ds):
    ranks=np.array(ds,dtype=np.int64);offs=np.r_[0,np.cumsum((1<<ranks)-1)]
    if ranks.sum()<=64:
        packed=np.zeros(S.shape[1],np.uint64)
        for k,r in enumerate(S):
            packed|=r.astype(np.uint64)<<int(ranks[:k].sum())
        z=np.unique(packed,return_index=True)[1]
    else:
        z=np.unique(S.T,axis=0,return_index=True)[1]
    piv={}; tt=time.monotonic()
    for row in S[:,z].T:
        v=0
        for i,x in enumerate(row):
            if x:v|=1<<(int(offs[i])+int(x)-1)
        while v:
            i=v.bit_length()-1
            p=piv.get(i)
            if p is None:piv[i]=v;break
            v^=p
    n=int(offs[-1]); non=[i for i in range(n) if i not in piv]
    basis=[]
    for j in non:
        v=1<<j
        for i in sorted(piv):
            if (v&piv[i]).bit_count()&1:v|=1<<i
        basis.append(v)
    return offs,list(map(int,z)),piv,basis,time.monotonic()-tt

def supports(u,offs):
    return [[j-start+1 for j in range(start,end) if u>>j&1] for start,end in zip(offs,offs[1:])]

def linear(a):
    V=set(a)|{0}; n=len(V)
    if n&(n-1):return False
    B={0}
    for w in V:
        if w in B:continue
        C={w^v for v in B}
        if not C.issubset(V):return False
        B.update(C)
    return True

def main(a):
    q,*_=load_inputs(a.parent,a.ref,a.margin)
    blocks=list(map(quot,json.loads(a.plan.read_text())['blocks']))
    ds=list(map(len,blocks)); S=np.array([syndrome(q,b) for b in blocks])
    offsets,indices,piv,basis,sec=kernel(S,ds)
    r=dict(inputs_N=3133452,care_rows=len(q),unique_constraint_rows=len(indices),codimensions=ds,
           bin_variables=int(offsets[-1]),rank=len(piv),nullity=len(basis),margin_ticks=a.margin,elapsed_elimination_seconds=sec,
           basis=[dict(support_shape=list(map(len,supports(v,offsets))),integer_bitmask=hex(v)) for v in basis])
    def linear_form(a,d):
        ss=set(a)
        weight=sum(1<<i for i in range(d) if (1<<i) in ss)
        return weight if all((s in ss)==bool((s & weight).bit_count()&1) for s in range(1<<d)) else None
    forms=[[linear_form(a,d) for a,d in zip(supports(w,offsets),ds)] for w in basis]
    r['basis_as_linear_forms']=forms
    r['kernel_all_linear']=all(x is not None for row in forms for x in row)
    r['basis_annihilates_rows']=all(all(sum((v>>(int(offsets[i])+int(z)-1))&1 for i,z in enumerate(row) if z)%2==0
                                        for row in S.T) for v in basis)
    assert r['basis_annihilates_rows']
    if r['kernel_all_linear'] and min(ds)>=2:
        # Nonzero linear function has even support size 2^(d-1).
        # The nonzero part of any positive-dimensional subspace has ODD size.
        r['affine_widenings']='only the trivial one, by support parity'
    elif len(basis)<=15:
        U={0}
        for w in basis:U|={u^w for u in U}
        v=[supports(w,offsets) for w in U if w]
        r['affine_widenings']=[p for p in v if all(map(linear,p))]
    else:r['affine_widenings']=None
    print({k:v for k,v in r.items() if k!='basis'},flush=True)
    a.out.write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':
    p=ArgumentParser()
    for n in ('parent','ref','plan','out'):p.add_argument('--'+n,type=Path,required=True)
    p.add_argument('--margin',type=int,default=1318992);main(p.parse_args())
