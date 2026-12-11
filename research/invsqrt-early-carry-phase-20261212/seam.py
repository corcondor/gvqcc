#!/usr/bin/env python3
"""Certify shared carry and test degree-2 control before/after it."""
import argparse,json
from pathlib import Path
import kickmix as km
import numpy as np
from trace_kmb import replay,rotations,target,U,N
from quadratic_certificate import audit
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("parent",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
c=km.Circuit.from_file(str(a.parent));lines=str(c).splitlines()
assert lines[10936:10942]==["CX q0 q1","CX q25 q31","CX q1 q31","CX q0 q25","CCX q32 q1 q25","CX q25 q31"]
sites=[z[1] for z in rotations(lines)[:2]]
base,cuts,pred,info=replay(c,lines,N,17,sites,{10936,10940,10941,10942})
t,tol=target(N);tol=tol+32;r=(t-base).view(np.int64)
f1=np.abs(r)>tol
lo=int((r[f1]-tol[f1]).max());hi=int((r[f1]+tol[f1]).min())
f0=((r+tol)<lo)|((r-tol)>hi)
def b(c,q):return (cuts[c]>>q)&1
x,y,A,B,pivot=[b(10936,j) for j in (0,1,25,31,32)]
carry=pivot&(x^y)
va=A^x^carry;vb=B^y^carry
d={"shared_carry_checks":dict(q25=int((va!=b(10942,25)).sum()),
       q31=int((vb!=b(10942,31)).sum()),
       parity=int(((va^vb)!=(A^B^x^y)).sum()),
       transported_phase_controls=[int(((1-z)!=pred[site]).sum()) for z,site in zip((va,vb),sites)]),
       "inputs":N,"seed":17,"angle_interval_ticks":[lo,hi],"slack_ticks":32,
       "forced_0":int(f0.sum()),"forced_1":int(f1.sum()),"degree_tests":{},**info}
idx=np.flatnonzero(f0|f1);np.random.default_rng(20261212).shuffle(idx)
for k,st in cuts.items():
    d["degree_tests"][str(k)]={j:audit(st,f1,idx,36,j) for j in (1,2)}
a.out.write_text(json.dumps(d,separators=(",",":"))+"\n")
print(d["shared_carry_checks"])
print({k:{j:(v["feasible"],len(v.get("certificate",[]))) for j,v in x.items()} for k,x in d["degree_tests"].items()})

