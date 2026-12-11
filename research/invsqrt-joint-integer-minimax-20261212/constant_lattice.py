#!/usr/bin/env python3
"""Can a whole A0 slice be fixed to zero within the exact verifier intervals?"""
from pathlib import Path
import argparse,json
import numpy as np
from refit_intercept import read_total
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("circuit",type=Path);p.add_argument("coeff",type=Path)
p.add_argument("--out",type=Path,required=True);a=p.parse_args()
ph=read_total(Path("orig/narrow/audit34.py"),a.circuit)
t=np.memmap("work/exact_target.bin",dtype="<u8",mode="r",shape=(len(ph),2))
err=(ph-t[:,0]).view(np.int64);tol=t[:,1].astype(np.int64)
x=np.arange(1,len(ph)+1,dtype=np.int64);e=np.frexp(x)[1].astype(np.int64)-1
pa=e%2;ss=(20+pa-e)//2;row=((x<<(21-e))-(1<<21))//32768+64*pa
w=np.int64(1)<<(24+ss)
old=json.loads(a.coeff.read_text())
out={}
a.out.mkdir(parents=True,exist_ok=True)
for width in (1,2,3,4):
    mod=1<<width
    vals=[l.copy() for l in old]; margins=[]
    for k,v in enumerate(old):
        idx=row==k;r,t,st=err[idx],tol[idx],w[idx]
        def interval(m):
            x=t-m
            lo=int(np.max(-((x+r)//st)))+v[0]
            hi=int(np.min((x-r)//st))+v[0]
            return ((max(lo,0)+mod-1)//mod)*mod, min(hi,(1<<30)-1)
        lo=-(1<<42);hi=int(t.min())
        while lo<hi:
            m=(lo+hi+1)//2
            l,u=interval(m)
            if l<=u:lo=m
            else:hi=m-1
        c,d=interval(lo)
        assert c<=d
        vals[k][0]=min(d//mod*mod,max(c,round(v[0]/mod)*mod))
        margins.append(lo)
    out[width]={"min_margin":min(margins),"worst_chart":int(np.argmin(margins)),"margins":margins}
    (a.out/f"bits{width}.json").write_text(json.dumps(vals)+"\n")
(a.out/"lattice.json").write_text(json.dumps(out,indent=2)+"\n")
print([(k,d["min_margin"]) for k,d in out.items()])
