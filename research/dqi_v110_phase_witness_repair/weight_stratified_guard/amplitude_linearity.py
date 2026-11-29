"""Native GF(2) additivity tests with three legal weight-17 syndromes each."""
import argparse, hashlib, itertools, json
from pathlib import Path
import numpy as np
import kickmix as km
from adjoint_native import execute, v, digest
from bridge import H,fir

def run(p,n,seed):
    rng=np.random.default_rng(seed)
    sp=v.ProblemSpecDQI.benchmark_instance()
    tables=v.FieldTables(km.GF2Field(12))
    polys=[]; masks=[]; phases=[]
    row=np.arange(1,71)[:,None]
    for mode in ('same_support','overlap_nine'):
        for i in range(n):
            sel=rng.choice(4095,size=25,replace=False)
            a,b=(sel[:17],sel[:17]) if mode=='same_support' else (sel[:17],np.r_[sel[:9],sel[17:]])
            av=rng.integers(1,4096,size=17,dtype=np.int64)
            bv=rng.integers(1,4096,size=17,dtype=np.int64)
            bv=np.where(av==bv,(bv%4095)+1,bv)
            if mode=='overlap_nine':bv[:8]=av[:8]
            p0=np.zeros(4095,np.int64);p0[a]=av
            p1=np.zeros_like(p0);p1[b]=bv
            query=rng.integers(0,4096,size=4095,dtype=np.int64)
            assert np.count_nonzero(query)
            for vector in [p0,p1,p0^p1]:
                support=np.flatnonzero(vector)
                assert len(support)==17
                poly=np.bitwise_xor.reduce(tables.antilog[(tables.log[vector[support]][None,:]+row*support[None,:])%4095],axis=1)
                polys.append(poly);masks.append(query)
                phases.append(sum(int(z).bit_count() for z in vector[support]&query[support])%2)
    x=np.asarray(polys);s=v.to_bits(x,12);e=v.to_bits(np.asarray(masks),12);ph=np.asarray(phases,dtype=bool)
    triples=np.arange(6*n).reshape(2*n,3)
    assert not (s[:,triples[:,0]]^s[:,triples[:,1]]^s[:,triples[:,2]]).any()
    ret=execute(p,s,[('trios',seed+1,e,ph)],(3131123,))['trios']
    z=ret[-1]['syndrome'];delta=z^s
    err=(z!=s).any(axis=0)
    guard=ret[0]['guard'].reshape(-1)
    assert guard.all()
    qw=(delta.reshape(70,12,-1)*(1<<np.arange(12))[None,:,None]).sum(axis=1).T
    frozen=np.asarray([not any(fir(H,list(map(int,l)))) for l in qw]).reshape(-1,3)
    nz=(delta[:,triples[:,0]]^delta[:,triples[:,1]]^delta[:,triples[:,2]])
    num=nz.sum(axis=0)
    outcomes=[]
    for kind,idx in [('same_support',slice(0,n)),('overlap_nine',slice(n,2*n))]:
        outcomes.append(dict(kind=kind,triples=n,individually_failed=int(err.reshape(-1,3)[idx].sum()),
            frozen_annihilator_lanes=int(frozen[idx].sum()),exact_xor_triples=int((num[idx]==0).sum()),
            min_wrong_xor_bits=int(num[idx].min()),max_wrong_xor_bits=int(num[idx].max())))
    with p.open('rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='unmodified #385, branch enabled, legal weight-17 trios',sha256=sha,seed=seed,
                outcome=outcomes,syndrome_out_hash=digest(z))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('kmb',type=Path);ap.add_argument('--trios',type=int,default=64);ap.add_argument('--seed',type=int,default=202611290520);a=ap.parse_args()
    print(json.dumps(run(a.kmb,a.trios,a.seed),indent=2))
