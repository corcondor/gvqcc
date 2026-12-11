#!/usr/bin/env python3
"""Joint minimax refit after deleting each rotation. Integer final evaluation.
LP works in phase ticks / 2^27; all other KMB instructions preserved."""
import argparse,hashlib,json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import kickmix as km
from trace_kmb import rotations,replay,target,U,N

S=2**27
def fit(mask, res, tol, rows, deleted):
    js=[j for j in range(mask.shape[0]) if j!=deleted]
    trace=mask[js]
    rr=res.astype(float)/S;tt=tol.astype(float)/S
    rows=rows.copy()
    for step in range(18):
        f=trace[:,rows].T.astype(float)
        a=np.vstack((np.c_[f,tt[rows]],np.c_[-f,tt[rows]]))
        b=np.r_[rr[rows],-rr[rows]]
        cost=np.r_[np.zeros(len(js)), -1.]
        sl=linprog(cost,A_ub=a,b_ub=b,bounds=[(None,None)]*len(js)+[(None,None)],
                   method="highs-ds")
        if not sl.success:return dict(optimization_error=str(sl.message),deleted=deleted)
        coeff=np.rint(sl.x[:-1]*S).astype(np.int64)
        diff=res.copy()
        for row,x in zip(trace,coeff):diff-=row*x
        ratio=np.abs(diff)/tol
        worst=int(np.argmax(ratio)); peak=float(ratio[worst])
        miss=int((np.abs(diff)>tol).sum())
        worsts=np.concatenate([np.argpartition(v,-128)[-128:] for v in (diff/tol,-diff/tol)])
        if peak+sl.x[-1]<2e-7 or step==17 or (deleted!=0 and -sl.x[-1]>1.001):
            return dict(deleted=deleted,iterations=step+1,rows=len(rows),
                        sampled_lp_minimax=float(-sl.x[-1]),max_error_ratio=peak,
                        worst_x=worst+1,violations=miss,margin_ticks=int((tol-np.abs(diff)).min()),
                        fitted_change_ticks={j:int(v) for j,v in zip(js,coeff)})
        nr=np.union1d(rows,worsts)
        if len(nr)==len(rows):return dict(deleted=deleted,optimization_error="screen stalled")
        rows=nr

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent",type=Path);p.add_argument("--seed",type=int,default=17)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    c=km.Circuit.from_file(str(a.parent));lines=str(c).splitlines()
    rots=rotations(lines);sites=[r[1] for r in rots]
    old=np.array([round(r[0]*(U//2)) for r in rots],dtype=np.int64)
    b,_,on,s=replay(c,lines,N,a.seed,sites,set())
    mask=np.vstack([on[i].astype(bool) for i in sites]);del on
    for th,row in zip(old,mask):b+=row.astype(np.uint64)*th.view(np.uint64)
    ex,tol=target(N);e=(ex-b).view(np.int64)
    init=np.unique(np.r_[np.arange(0,N,2048),np.argsort(e/tol)[:1024],np.argsort(-e/tol)[:1024]])
    a.out.mkdir(parents=True,exist_ok=True)
    results=[]
    for deleted in range(len(sites)):
        r=fit(mask,e+old[deleted]*mask[deleted],tol,init,deleted)
        if r.get("violations")==0 and r.get("margin_ticks",0)>0:
            child=list(lines)
            for j,val in r["fitted_change_ticks"].items():
                i=sites[j];fields=child[i].split()
                angle=rots[j][0]+Fraction(val,U//2)
                fields[2]=f"{angle.numerator}/{angle.denominator}"
                child[i]=" ".join(fields)
            child.pop(sites[deleted])
            # Always use exact dyadic decimal syntax for KMX round trip.
            from decimal import Decimal,localcontext
            with localcontext() as dc:
                dc.prec=180
                for i,l in enumerate(child):
                    if l.startswith("Z_POW"):
                        f=l.split()
                        if "/" in f[2]:
                            v=Fraction(f[2]);f[2]=str(Decimal(v.numerator)/Decimal(v.denominator))
                            child[i]=" ".join(f)
            ck=km.Circuit("\n".join(child)+"\n")
            dst=a.out/f"drop-{deleted:02d}.kmb";ck.to_file(dst,format="kmb")
            r["kmb_sha256"]=hashlib.sha256(dst.read_bytes()).hexdigest()
        results.append(r)
        receipt=dict(parent=hashlib.sha256(a.parent.read_bytes()).hexdigest(),seed=a.seed,
                     inputs=N,parent_margin_ticks=int((tol-np.abs(e)).min()),sites=sites,**s,
                     results=results)
        (a.out/"joint_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
        print({k:v for k,v in r.items() if k!="fitted_change_ticks"},flush=True)
if __name__=="__main__":main()

