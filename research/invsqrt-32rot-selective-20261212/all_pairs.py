#!/usr/bin/env python3
"""Search every pair of the parent's fine rotations, fixed other angles.
The 16 two-control truth tables are not assumed physically co-located.
The screen is sound for rejection; survivors checked on all legal x."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import kickmix as km
from trace_kmb import rotations,replay,target,U,N

def class_extrema(z,l,u):
    groups=[]
    for k in range(4):
        inds=np.flatnonzero(z==k)
        if not len(inds):
            groups.append(None)
            continue
        lo=l[inds];hi=u[inds]
        i=inds[np.argmax(lo)];j=inds[np.argmin(hi)]
        groups.append((int(l[i]),int(u[j]),int(i),int(j)))
    return groups
def fit(groups,weights,margin=0):
    near=[]
    for pat in range(16):
        L,H=-(1<<62),(1<<62)
        for k,g in enumerate(groups):
            if g is None:continue
            a,b=g[:2];a+=weights[k]+margin;b+=weights[k]-margin
            if (pat>>k)&1: L=max(L,a);H=min(H,b)
            elif not a<=0<=b:break
        else:
            if L<=H:near.append((pat,L,H))
    return near

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent",type=Path);p.add_argument("--seed",type=int,default=-1)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    c=km.Circuit.from_file(str(a.parent));lines=str(c).splitlines()
    rots=rotations(lines);sites=[r[1] for r in rots]
    ang=np.array([round(r[0]*(U//2)) for r in rots],dtype=np.int64)
    b,_,on,s=replay(c,lines,N,a.seed,sites,set())
    # Compact each global control as a bit plane; one boolean per x transient.
    masks=np.vstack([on[i].astype(bool) for i in sites]);del on
    for th,row in zip(ang,masks):b+=row.astype(np.uint64)*th.view(np.uint64)
    ex,tol=target(N);e=(ex-b).view(np.int64)
    l=(e-tol);u=e+tol
    ixs=np.unique(np.r_[np.arange(0,N,256),np.argsort(u)[:5000],np.argsort(-l)[:5000]])
    small=masks[:,ixs]; sl=l[ixs];su=u[ixs]
    out=dict(parent=hashlib.sha256(a.parent.read_bytes()).hexdigest(),
       inputs=N, seed=a.seed, parent_baseline_margin=int(np.minimum(-l,u).min()),
       pairs=0,screen_slack_ticks=32,screen_rows=len(ixs),rejected_on_screen=0,
       full_candidate_pairs=0,feasible=[],**s)
    for i,q0 in enumerate(small):
        for j in range(i):
            out["pairs"]+=1
            wt=[0,int(ang[i]),int(ang[j]),int(ang[i]+ang[j])]
            gg=class_extrema(q0.astype(np.uint8)+2*small[j],sl-32,su+32)
            if not fit(gg,wt):
                out["rejected_on_screen"]+=1
                continue
            out["full_candidate_pairs"]+=1
            gg=class_extrema(masks[i].astype(np.uint8)+2*masks[j],l,u)
            for pat,lb,ub in fit(gg,wt):
                lo=0;hi=int(tol.max())
                while lo<hi:
                    m=(lo+hi+1)//2
                    if any(z[0]==pat for z in fit(gg,wt,m)):lo=m
                    else:hi=m-1
                _,lb,ub=next(z for z in fit(gg,wt,lo) if z[0]==pat)
                out["feasible"].append(dict(indices=[i,j], sites=[sites[i],sites[j]],
                    physical=[rots[i][2],rots[j][2]],old_angles=[wt[1],wt[2]],
                    truth_table=pat,angle_ticks=max(lb,min(ub,wt[3])),min_margin_ticks=lo))
    a.out.write_text(json.dumps(out,indent=2)+"\n")
    print(out)
if __name__=="__main__":main()

