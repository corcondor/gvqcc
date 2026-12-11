#!/usr/bin/env python3
"""Find exact equal sums of the rotation controls, not approximate angle fits."""
import argparse,hashlib,itertools,json
from decimal import Decimal,localcontext
from pathlib import Path
import numpy as np
import kickmix as km

N=3133452;U=1<<64; PIN='732bf2646204a6b21e34ae2faf557b53350aec6b3755e2232b5ae197fa714b35'
def four(A,i,j,k,l):
    return ((A[i]^A[j])==(A[k]^A[l])) and ((A[i]&A[j])==(A[k]&A[l]))
def encode(a):
    with localcontext() as c:
        c.prec=100
        return format(Decimal(a%U)/Decimal(1<<63),'f')
def cost(v):
    return 0 if not v%(1<<62) else 1 if not v%(1<<61) else 50
def find(P):
    n=len(P)
    # Random linear 64-bit fingerprints guarantee no missed true identity.
    I=np.unique(np.r_[np.arange(1,1025),np.random.default_rng(120).integers(0,N,8192)])
    T=((P[:,I>>3]>>(I&7).astype(np.uint8))&1).astype(np.uint64)
    H=list(map(int,T@np.random.default_rng(67).integers(0,np.iinfo(np.uint64).max,len(I),dtype=np.uint64)))
    H+=[0]; A=[int.from_bytes(q,'little') for q in P]+[0]
    D={}; relations=[]; rejects=0
    for i,j in itertools.combinations(range(n+1),2):
        h=(H[i]+H[j])%U
        bucket=D.setdefault(h,[])
        for k,l in bucket:
            if four(A,i,j,k,l) and len({i,j,k,l})==4:relations.append((i,j,k,l))
            else:rejects+=1
        bucket.append((i,j))
    return relations,dict(signature_buckets=len(D),pair_checks=n*(n+1)//2,skipped_or_false=rejects,panel=len(I))
def reduce(W,rels):
    n=len(W)-1;ops=[]
    for _ in range(n):
        options=[]
        for i,j,k,l in rels:
            a=(i,j,k,l); signs=(1,1,-1,-1)
            pri=sum(cost(W[u]) for u in a)
            for v,sign in zip(a,signs):
                if v==n or cost(W[v])!=50:continue
                t=-W[v]*sign
                o=[(W[u]+t*s)%U if u<n else 0 for u,s in zip(a,signs)]
                gain=pri-sum(map(cost,o))
                if gain>0: options.append((gain,max(abs(min(w,U-w)) for w in o),v,a,o))
        if not options:break
        gain,_,v,a,o=max(options,key=lambda x:(x[0],-x[1]))
        for u,w in zip(a,o): W[u]=w
        ops.append(dict(removed=v,relation=a,weights=o,weighted_gain=gain))
    return ops
def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    P=np.load('P.npy',mmap_mode='r'); W=json.loads(Path('angles.json').read_text())+[0]
    rel,meta=find(P)
    print('relations',len(rel),meta,flush=True)
    meta.update(relations=rel,candidate_angles=len(W)-1,operations=reduce(W,rel))
    a.out.mkdir(exist_ok=True,parents=True)
    if meta['operations']:
        c=km.Circuit.from_file(str(a.parent));k=0;lines=[]
        for l in str(c).splitlines():
            if l.startswith('Z_POW '):
                w=W[k];k+=1
                if w%U==0:continue
                x,q,_=l.split();l=f'{x} {q} {encode(w)}'
            lines.append(l)
        assert k==len(W)-1
        dst=a.out/'additive.kmb';c=km.Circuit('\n'.join(lines)+'\n');c.to_file(dst,format='kmb')
        meta.update(sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),rotation_count=sum(cost(w)==50 for w in W))
    (a.out/'additive.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
