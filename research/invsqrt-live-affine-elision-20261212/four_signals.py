#!/usr/bin/env python3
"""Meet in the middle: necessary screen for XOR of up to 4 historical wires."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from elide import PIN
from trace_kmb import km,replay,target,rotations,N

def project(bits):
    """XOR the 12 blocks of 64. All-ones maps to zero, covering complements."""
    assert len(bits)==96
    return int(np.bitwise_xor.reduce(np.frombuffer(bits,dtype='<u8')))
def trial(c,ls,x,label):
    assert len(x)==768
    yy=project(np.packbits(label,bitorder='little'))
    sig={0};cuts=0
    def collect(i,q,stack):
        nonlocal cuts
        if len(stack)!=1:return
        cuts+=1
        sig.update(project(b) for b in q)
    replay(c,ls,len(x),-1,[],set(),xs=x,callback=collect)
    v=np.array(sorted(sig),np.uint64);n=len(v)
    A=np.empty(n*(n-1)//2,np.uint64);k=0
    for i,z in enumerate(v[:-1]):
        d=n-i-1;A[k:k+d]=z^v[i+1:];k+=d
    A.sort()
    counts=0;pair=bool(yy in sig)
    steps=1<<19
    for i in range(0,len(A),steps):
        y=A[i:i+steps]^np.uint64(yy)
        j=np.searchsorted(A,y)
        j[j==len(A)]=0
        counts+=int((A[j]==y).sum())
    return dict(eligible_cuts=cuts,projected_columns=n,output_projection_hex=f'{yy:016x}',pair_count=len(A),
      projected_pair_matches=pair,projected_four_matches=counts,
      excludes_all_at_most_four=yy!=0 and not pair and not counts)
def main(p,out):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(p));ls=str(c).splitlines()
    a,*_=replay(c,ls,N,-1,{v[1] for v in rotations(ls)[:2]})
    t,tol=target(N);r=(t-a).view(np.int64)
    data=dict(parent=PIN,method="Fixed 31 angles; unconstrained storage across stages; projection kernel can only cause false survivors.",screens=[])
    for m in (18872157,0):
        l=r-tol+m;h=r+tol-m
        one=(l>0)|(h<0);alo=int(l[one].max());ahi=int(h[one].min())
        assert alo<=ahi
        zero=(l>ahi)|(h<alo)
        rng=np.random.default_rng(713)
        ix=np.sort(np.r_[rng.choice(np.flatnonzero(one),192,replace=False),rng.choice(np.flatnonzero(zero),576,replace=False)])
        ix=ix[rng.permutation(len(ix))]  # Decorrelate the 12 folded blocks.
        s=trial(c,ls,ix+1,one[ix]);s.update(margin=m,sample_inputs=(ix+1).tolist())
        data['screens'].append(s)
        print({k:v for k,v in s.items() if k!='sample_inputs'},flush=True)
    out.write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
