#!/usr/bin/env python3
"""Exact integer re-optimization of chart intercepts from a serialized KMB.
The rotation synthesis objective uses the minimum absolute phase margin.
Alternative: weighted relative feasibility (rounded up on a 2^20 grid).
"""
import argparse, json, math, types
from pathlib import Path
import numpy as np
N=3133452
R=1<<20
def read_total(donor, path):
    s=donor.read_text()
    pos=s.index("    margin = 1 << 64")
    mod=types.ModuleType("exact_phase_extractor")
    exec(compile(s[:pos]+"    return total\n",str(donor),"exec"),mod.__dict__)
    return mod.verify(path)
def opt(err,tol,step,lo,hi,mode):
    # err = (current phase - target), hence new err=err+step*delta
    def interval(level):
        assert mode=="margin"
        radius=tol-level
        if radius.min()<0:return 1,0
        a=int(np.max(-((radius+err)//step)))
        b=int(np.min((radius-err)//step))
        return a,b
    if mode=="margin":
        while lo<hi:
            m=(lo+hi+1)//2;a,b=interval(m)
            if a<=b:lo=m
            else:hi=m-1
    else:
        while lo<hi:
            m=(lo+hi)//2;a,b=interval(m)
            if a<=b:hi=m
            else:lo=m+1
    a,b=interval(lo)
    assert a<=b
    return max(a,min(0,b)),lo
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("audit",type=Path)
    p.add_argument("circuit",type=Path);p.add_argument("coeff",type=Path)
    p.add_argument("--mode",choices=("margin","relative"),required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    phases=read_total(a.audit,a.circuit)
    vals=[math.isqrt((1<<130)//i) for i in range(1,N+1)]
    target=np.array([((v+1)//2)%2**64 for v in vals],np.uint64)
    tol=np.array([v>>25 for v in vals],np.int64);del vals
    error=(phases-target).view(np.int64)
    x=np.arange(1,N+1,dtype=np.int64)
    e=np.frexp(x)[1].astype(np.int64)-1
    parity=e%2;s=(20+parity-e)//2
    row=((x<<(21-e))-(1<<21))//32768 + 64*parity
    step=np.int64(1)<<(24+s)
    assert step.min()>0
    table=json.loads(a.coeff.read_text());fitted=error.copy(); details=[]
    for k in range(128):
        ids=row==k;v=error[ids];t=tol[ids];w=step[ids]
        margin=int(np.min(t-np.abs(v)))
        if a.mode=="margin":
            delta,level=opt(v,t,w,margin,int(t.min()),a.mode)
        else:
            # Binary-search ratio at a fine but overflow-safe q20 resolution;
            # compute tol*level using split arithmetic to avoid int64 overflow.
            delta,level=relative(v,t,w)
        table[k][0]+=delta
        assert 0<=table[k][0]<(1<<30)
        fitted[ids]+=w*delta
        details.append([k,delta,int(np.min(t-np.abs(fitted[ids]))),level])
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"coefficients.json").write_text(json.dumps(table)+"\n")
    (a.out/"predicted.json").write_text(json.dumps({"mode":a.mode,
       "parent_margin_ticks":int(np.min(tol-np.abs(error))),
       "new_margin_ticks":int(np.min(tol-np.abs(fitted))),"details":details,
       "violations":int((np.abs(fitted)>tol).sum()),"worst_ratio":float(np.max(np.abs(fitted)/tol))},indent=2)+"\n")
def relative(v,t,w):
    def iv(q):
        r=(t//R)*q+((t%R)*q)//R
        return int(np.max(-((r+v)//w))),int(np.min((r-v)//w))
    l=0;h=math.ceil(float(np.max(np.abs(v)/t))*R)+2
    while l<h:
        m=(l+h)//2;a,b=iv(m)
        if a<=b:h=m
        else:l=m+1
    a,b=iv(l)
    return max(a,min(0,b)),l
if __name__=="__main__":main()

