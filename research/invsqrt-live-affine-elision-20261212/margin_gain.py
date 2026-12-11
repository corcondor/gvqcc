#!/usr/bin/env python3
"""Try to improve score at 33 rotations by replacing one control at a different cut."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from elide import fit,PIN
from trace_kmb import km,replay,target,rotations,N,U
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src)); ls=str(c).splitlines(); rs=rotations(ls)
    full,_,cols,_=replay(c,ls,N,-1,{v[1] for v in rs[:8]})
    full=full.copy()
    ticks=[round(v[0]*(U//2)) for v in rs[:8]]
    for (_,i,_),a in zip(rs[:8],ticks):
        full+=(cols[i].astype(np.uint64)*np.uint64(int(a)%U))
    targ,tol=target(N);res=(targ-full).view(np.int64)
    M=int((tol-np.abs(res)).min());assert M>0
    rows=[];rng=np.random.default_rng(245)
    for (_,old,qold),a in zip(rs[:8],ticks):
        r=res+cols[old].astype(np.int64)*a
        for m in (int(M*1.05),M+1):
            l=r-tol+m;h=r+tol-m
            one=(l>0)|(h<0)
            s=dict(removed_line=old,old_angle=a,parent_margin_ticks=M,required_margin_ticks=m)
            if not one.any():s.update(rotations_without_replacement=32);rows.append(s);continue
            lo=int(l[one].max());hi=int(h[one].min())
            if lo>hi:s.update(impossible_interval=[lo,hi]);rows.append(s);continue
            zero=(l>hi)|(h<lo)
            ix=np.unique(np.r_[rng.choice(np.flatnonzero(one),min(256,int(one.sum())),replace=False),
                rng.choice(np.flatnonzero(zero),min(768,int(zero.sum())),replace=False)])
            label=np.packbits(one[ix],bitorder='little')
            keep={}
            def cb(i,q,stk):
                if len(stk)!=1:return
                good=fit({**dict(enumerate(q)),len(q):stk[0]},label)
                if good is not None:keep[i]=good
            replay(c,ls,len(ix),-1,[],set(),xs=ix+1,callback=cb)
            samples=len(keep)
            if keep:
                force=np.flatnonzero(one|zero)
                # Add the tightest exact limits of the original angle, plus a 12K
                # force subsample; a full-domain angle check follows for survivors.
                use=np.unique(np.r_[rng.choice(force,min(12288,len(force)),replace=False),np.argmin(tol-np.abs(res))])
                use=use[(one|zero)[use]]
                label=np.packbits(one[use],bitorder='little')
                def chk(i,q,stk):
                    if i not in keep:return
                    v=fit({**dict(enumerate(q)),len(q):stk[0]},label)
                    if v is None:del keep[i]
                    else:keep[i]=v
                replay(c,ls,len(use),-1,[],set(),xs=use+1,callback=chk)
            matches={}
            if keep:
                def fullcheck(i,q,stk):
                    if i not in keep:return
                    mask=keep[i]
                    f=stk[0].copy() if mask>>c.num_qubits&1 else np.zeros_like(stk[0])
                    for j,v in enumerate(q):
                        if mask>>j&1:f^=v
                    f=np.unpackbits(f,count=N,bitorder='little').astype(bool)
                    if np.any(one&~f) or np.any(zero&f):return
                    aa=int(l[f].max());bb=int(h[f].min())
                    if aa<=bb:matches[i]=[mask,aa,bb]
                replay(c,ls,N,-1,[],set(),callback=fullcheck)
            s.update(angle_interval=[lo,hi],sample_survivors=samples,refined_sample_survivors=len(keep),full_survivors=matches)
            rows.append(s);print(str(s)[:1000],flush=True)
    out.write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
