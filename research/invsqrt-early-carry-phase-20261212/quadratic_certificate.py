#!/usr/bin/env python3
"""Degree <=2 GF(2) certificate on snapshots. Retains original row provenance."""
import argparse
import json
from pathlib import Path
import numpy as np
from select_predicate import constraints
def lift(word,n,degree):
    y=word | (1<<n)
    if degree==1:return y
    offset=n+1
    for j in range(n-1):
        if word>>j&1:
            y|=(word>>(j+1))<<offset
        offset+=n-1-j
    return y
def audit(st,labs,idx,n,deg):
    piv={}
    for u in idx:
        w=int(st[u]); a=lift(w,n,deg); rhs=bool(labs[u])
        proof=1<<len(piv)
        while a:
            j=a.bit_length()-1
            p=piv.get(j)
            if p is None:
                piv[j]=a,rhs,proof,int(u)
                break
            a^=p[0];rhs^=p[1];proof^=p[2]
        else:
            if rhs:
                rows=[p[3] for j,p in enumerate(piv.values()) if proof>>j&1]+[int(u)]
                z=0;v=False
                for i in rows:z^=lift(int(st[i]),n,deg);v^=bool(labs[i])
                assert z==0 and v
                return dict(feasible=False,rank=len(piv),certificate=[
                    {"x":i+1,"physical_word_hex":hex(int(st[i])),"forced":int(labs[i])}
                    for i in sorted(rows)])
    return dict(feasible=True,rank=len(piv))
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("dir",type=Path)
    a=p.parse_args()
    d=json.loads((a.dir/"receipt.json").read_text())
    with np.load(a.dir/"trace.npz",allow_pickle=False) as f:
        r,t=f["residual"],f["tolerance"]
        t=t+32  # protects against rounding of 46 phase gates
        aa,b=constraints(r,t,sum(d["angles_ticks"]),0)
        assert (aa|b).all()
        forced1=np.abs(r)>t
        lo=int((r[forced1]-t[forced1]).max())
        hi=int((r[forced1]+t[forced1]).min())
        assert lo<=hi
        forced0=((r+t)<lo)|((r-t)>hi)
        assert not (forced0&forced1).any()
        out={"angle_interval_ticks":[lo,hi], "slack_ticks":32,
             "uniform_forced_0":int(forced0.sum()), "uniform_forced_1":int(forced1.sum())}
        for case,keep,lab in (("fixed_sum",aa^b,b),("any_angle",forced0|forced1,forced1)):
            idx=np.flatnonzero(keep)
            np.random.default_rng(20261212).shuffle(idx)
            out[case]={k:{j:audit(f[k],lab,idx,d["width"],j) for j in (1,2)}
                       for k in ("early","late")}
    (a.dir/"degree_certificate.json").write_text(json.dumps(out,separators=(",",":"))+"\n")
    print({case:{k:{j:(v["feasible"],v["rank"],len(v.get("certificate",[]))) for j,v in x.items()} for k,x in out[case].items()} for case in ("fixed_sum","any_angle")})
if __name__=="__main__":main()

