#!/usr/bin/env python3
"""Necessary affine selector feasibility for arbitrary replacement angle, at every cut."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
from elide import fit,PIN
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'invsqrt-early-carry-phase-20261212'))
from trace_kmb import km,replay,target,rotations,N,U
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src)); ls=str(c).splitlines()
    sites={v[1] for v in rotations(ls)[:2]}
    base,*_=replay(c,ls,N,-1,sites)
    t,tol=target(N); res=(t-base).view(np.int64)
    data={"parent":PIN,"inputs":N,"omitted_z_pow_line_indices":sorted(sites),"rotation_count":32,"seed":-1,"screens":[]}
    for margin in (18872157,0): # Exact integer breakeven under unchanged paid and T.
        L=res-tol+margin; H=res+tol-margin
        one=(L>0)|(H<0); lo=int(L[one].max()); hi=int(H[one].min())
        zero=(L>hi)|(H<lo)
        if lo>hi:
            data['screens'].append(dict(margin=margin,relaxed_infeasible=True));continue
        assert not (zero&one).any()
        force=np.flatnonzero(zero|one)
        # A failed fit on any subset is an exact counterexample to existence.
        # If a cut survives, recheck on *every* forced input.
        rng=np.random.default_rng(313)
        ix=np.unique(np.r_[rng.choice(np.flatnonzero(one),min(128,one.sum()),replace=False),
                            rng.choice(np.flatnonzero(zero),min(512,zero.sum()),replace=False)])
        checked=set(); survive={}
        def screen(i,q,stack):
            if len(stack)!=1:return
            checked.add(i)
            coeff=fit({**dict(enumerate(q)),len(q):stack[0]},y)
            if coeff is not None:survive[i]=coeff
        y=np.packbits(one[ix],bitorder='little')
        replay(c,ls,len(ix),-1,[],set(),xs=ix+1,callback=screen)
        first=len(survive)
        # Match cut list first, then update the dictionary in place.
        def refine(i,q,stack):
            if i not in survive:return
            coeff=fit({**dict(enumerate(q)),len(q):stack[0]},y)
            if coeff is None: del survive[i]
            else:survive[i]=coeff
        if survive:
            y=np.packbits(one[force],bitorder='little')
            replay(c,ls,len(force),-1,[],set(),xs=force+1,callback=refine)
        s=dict(margin=margin,angle_min=lo,angle_max=hi,universal_required_ones=int(one.sum()),universal_required_zeros=int(zero.sum()),
               sampled_forced_inputs=len(ix),eligible_cuts=len(checked),initial_survivors=first,all_forced_row_survivors=survive)
        print(json.dumps(s)[:2500],flush=True);data['screens'].append(s)
    out.write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
