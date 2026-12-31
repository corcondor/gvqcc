"""Directly re-evaluate compatible pairs made from the six physical A9G3 singles."""
from pathlib import Path
import sys
import json
from itertools import combinations
import numpy as np
import joint as j
from combine import build,assert_direct
from pairs import reference

def check(source,trace):
    refs=reference()
    j.setup(source,refs)
    a=np.array([v for line in Path(trace).read_text().splitlines() for v in json.loads(line)])
    e2=j.parent['error_2']**2
    g0=j.parent['E_gap']
    r0=2*j.parent['Lambda']-g0
    a=a[(a[:,7]>1.e-10)&(a[:,2]+e2<=.02**2)&(a[:,3]<=.02)&(a[:,4]>3.914898)&(a[:,5]>49)&(a[:,4]<=2*a[:,5])]
    ds,p,w,dg,dr,dl=build(a)
    out=[]
    for i,k in combinations(range(len(a)),2):
        if int(a[i,0])//127==int(a[k,0])//127:continue
        x,y,u,v=ds[i],ds[k],p[i],p[k]
        delta=a[i,2]+a[k,2]+4*((x@y)*(u@v)+(x@v)*(y@u))
        e1,g,L,eff=j.physical(j.symmetric(x*w[i]+y*w[k]),dl[i]+dl[k])
        bound=(r0+dr[i]+dr[k])*max(3.914898,g0+dg[i]+dg[k])
        if g>3.914898:assert bound<=eff**2+1.e-8
        vals=[e1,(e2+delta)**.5,g,L,eff]
        rec=assert_direct(a,[i,k],refs,vals)
        rec['lower_bound']=float(np.sqrt(bound))
        rec['physical']=bool(e1<=.02 and e2+delta<=.02**2 and g>3.914898 and L>49 and g<=2*L)
        out.append(rec)
    return dict(singles=len(a),pairs=len(out),physical=sum(v['physical'] for v in out),records=out)

if __name__=='__main__':
    print(json.dumps(check(*sys.argv[1:]),indent=2,allow_nan=False))

