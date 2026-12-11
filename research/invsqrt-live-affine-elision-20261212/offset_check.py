#!/usr/bin/env python3
"""Can the unchanged 31 precision controls absorb a free constant phase?"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from elide import PIN
from trace_kmb import km,rotations,replay
P=1000000007
def rank(a):
    a=np.array(a,dtype=np.int64); j=0
    for k in range(a.shape[1]):
        nz=np.flatnonzero(a[j:,k])
        if not len(nz):continue
        i=j+nz[0];a[[i,j]]=a[[j,i]]
        a[j]=(a[j]*pow(int(a[j,k]),-1,P))%P
        a[j+1:]=(a[j+1:]-a[j+1:,k,None]*a[j])%P
        j+=1
    return j
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src));ls=str(c).splitlines();r=rotations(ls)
    x=np.unique(np.r_[np.arange(1,1201),np.random.default_rng(142).integers(1,3133453,2500)])
    _,_,on,_=replay(c,ls,len(x),-1,{v[1] for v in r},set(),xs=x)
    a=np.column_stack([on[v[1]] for v in r]+[np.ones(len(x),np.uint8)])
    q=rank(a)
    assert q==34 or rank(a[:,:-1])<=33
    r=dict(sample_inputs=len(x),rank_mod_prime=q,prime=P,columns=34,
      constant_independent_all_33=q==34, interpretation="Full column rank modulo a prime proves full rank over rationals.")
    out.write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
