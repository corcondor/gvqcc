#!/usr/bin/env python3
"""Retune 33 physical rotations to maximize the minimum absolute phase margin."""
import argparse,json,hashlib,math
from decimal import Decimal,localcontext
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import kickmix as km
from trace_kmb import rotations,replay,target,U,N

S=2**27
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("parent",type=Path);p.add_argument("--out",type=Path,required=True)
a=p.parse_args()
pbytes=a.parent.read_bytes()
c=km.Circuit.from_file(str(a.parent));lines=str(c).splitlines();rs=rotations(lines)
sites=[z[1] for z in rs]
base,_,on,s=replay(c,lines,N,17,sites,set())
mask=np.vstack([on[i].astype(bool) for i in sites]);del on
for (val,_,_),row in zip(rs,mask):
    base+=row.astype(np.uint64)*np.uint64(round(val*(U//2))%U)
target_,t=target(N);r=(target_-base).view(np.int64)
lo=(t-r)/S;hi=(t+r)/S
rows=np.unique(np.r_[np.arange(0,N,2048),np.argsort(lo)[:2048],np.argsort(hi)[:2048]])
for step in range(25):
    f=mask[:,rows].T.astype(float)
    mat=np.vstack((np.c_[f,np.ones(len(rows))],np.c_[-f,np.ones(len(rows))]))
    b=np.r_[hi[rows],lo[rows]]
    obj=np.r_[np.zeros(len(sites)),-1.]
    fit=linprog(obj,A_ub=mat,b_ub=b,bounds=[(None,None)]*len(obj),method="highs-ds")
    if not fit.success:raise RuntimeError(fit.message)
    delta=np.rint(fit.x[:-1]*S).astype(np.int64)
    err=r.copy()
    for m,y in zip(mask,delta):err-=m*y
    margin=t-np.abs(err)
    peak=int(margin.min());wanted=round(fit.x[-1]*S)
    print(step,len(rows),peak,wanted,int((margin<0).sum()),flush=True)
    if wanted-peak<=25:break
    pos=np.argpartition(t-err,127)[:128]
    neg=np.argpartition(t+err,127)[:128]
    new=np.union1d(rows,np.r_[pos,neg])
    if len(new)==len(rows):break
    rows=new
dst=a.out;dst.mkdir(parents=True,exist_ok=True)
d=dict(parent=hashlib.sha256(pbytes).hexdigest(), **s, old_margin_ticks=int((t-np.abs(r)).min()),
       new_margin_ticks=peak, min_x=int(margin.argmin()+1), worst_ratio=float((np.abs(err)/t).max()),
       fails=int((margin<0).sum()), seed=17,inputs=N, candidate_numerical_upper_bound_ticks=wanted,
       angle_deltas_ticks={i:int(x) for i,x in zip(sites,delta)},
       expected_cost_reduction_at_unchanged_gate_counts=36*33*.56/4*math.log2(peak/int((t-np.abs(r)).min())))
# For an independently checkable upper bound, rationalize LP dual
# multipliers and refuse to label approximate multipliers a certificate.
support=[]
for j,w in enumerate(fit.ineqlin.marginals.tolist()):
    if abs(w)<1e-12:continue
    q=Fraction(-w).limit_denominator(1_000_000)
    direction=1 if j<len(rows) else -1
    row=int(rows[j%len(rows)])
    support.append((q,direction,row))
dualok=bool(support) and all(q>=0 for q,_,_ in support)
dualok=dualok and sum(q for q,_,_ in support)==1
dualok=dualok and all(sum(q*sgn*int(mask[k,i]) for q,sgn,i in support)==0 for k in range(len(sites)))
if dualok:
    bound=sum(q*int(t[i]+sgn*r[i]) for q,sgn,i in support)
    d["exact_upper_bound_ticks"]=[bound.numerator,bound.denominator]
    d["dual"]=[dict(x=i+1, sign=sgn, weight=[q.numerator,q.denominator],
        feature_hex=hex(sum(int(mask[k,i])<<k for k in range(len(sites)))),
        residual=int(r[i]), tolerance=int(t[i])) for q,sgn,i in support]
if peak<=int((t-np.abs(r)).min()):
    d["new_circuit_status"]="not emitted; minimum margin did not improve"
    (dst/"margin_receipt.json").write_text(json.dumps(d,indent=2)+"\n")
    print(d)
    raise SystemExit(0)
new=list(lines)
with localcontext() as dc:
    dc.prec=180
    for (z,i,_),v in zip(rs,delta):
        tokens=new[i].split();ang=z+Fraction(int(v),U//2)
        tokens[2]=str(Decimal(ang.numerator)/Decimal(ang.denominator))
        new[i]=" ".join(tokens)
child=km.Circuit("\n".join(new)+"\n")
rev=str(child).splitlines()
assert len(child)==len(c) and len(rotations(rev))==len(sites)
assert all(old==after for i,(old,after) in enumerate(zip(lines,rev)) if i not in sites)
fn=dst/"margin33.kmb";child.to_file(fn,format="kmb")
loaded=km.Circuit.from_file(str(fn))
rev=str(loaded).splitlines()
assert len(rev)==len(lines) and all(old==after for i,(old,after) in enumerate(zip(lines,rev)) if i not in sites)
d["candidate"]=hashlib.sha256(fn.read_bytes()).hexdigest()
for seed in (17,31):
    actual,_,_,probe=replay(loaded,rev,N,seed,[],set())
    assert probe["input_restored"] and probe["ancilla_clean"]
    mm=t-np.abs((target_-actual).view(np.int64))
    assert mm.min()>=peak-32
    d[str(seed)]={**probe,"failures":int((mm<0).sum()),"margin_ticks":int(mm.min())}
(dst/"margin_receipt.json").write_text(json.dumps(d,indent=2)+"\n")
print(d)

