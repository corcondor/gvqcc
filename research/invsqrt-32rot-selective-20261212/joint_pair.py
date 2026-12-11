#!/usr/bin/env python3
"""Angle-refit diagnostic for 16 Boolean functions of the original two controls."""
import argparse,json,hashlib
from pathlib import Path
import kickmix as km
import numpy as np
from trace_kmb import rotations,replay,target,U,N
from joint_refit import fit

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("parent",type=Path);p.add_argument("--out",type=Path,required=True)
a=p.parse_args()
c=km.Circuit.from_file(str(a.parent));lines=str(c).splitlines();rs=rotations(lines)
sites=[r[1] for r in rs]
old=np.array([round(r[0]*(U//2)) for r in rs],dtype=np.int64)
base,_,on,s=replay(c,lines,N,17,sites,set())
mask=np.vstack([on[i].astype(bool) for i in sites]);del on
for th,row in zip(old[2:],mask[2:]):base+=row.astype(np.uint64)*th.view(np.uint64)
want,t=target(N);r=(want-base).view(np.int64)
init=np.unique(np.r_[np.arange(0,N,2048),np.argsort(r/t)[:1024],np.argsort(-r/t)[:1024]])
pairs=mask[0].astype(np.uint8)+2*mask[1]
out=dict(parent=hashlib.sha256(a.parent.read_bytes()).hexdigest(),seed=17,inputs=N,**s,results=[])
for pat in range(16):
    mask[1]=(pat>>pairs)&1
    z=fit(mask,r,t,init,0);z["truth_table"]=pat;out["results"].append(z)
    print({k:v for k,v in z.items() if k!="fitted_change_ticks"},flush=True)
    a.out.write_text(json.dumps(out,indent=2)+"\n")
