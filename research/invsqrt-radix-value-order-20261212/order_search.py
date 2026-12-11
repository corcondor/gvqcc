#!/usr/bin/env python3
"""Optimize physical digit scheduling for a fixed mixed-radix representation.

All digit phases commute once their lookup/unlookup is included; compute
the exact gate cost of each XOR table transition and solve Hamiltonian
path with a fixed initial and final coefficient slice.
"""
import argparse,itertools,json,os
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("table",type=Path);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    from narrow import A,Gates,load,RADIX
    rows=json.loads(a.table.read_text())
    low=[(r[1]>>3)&7 for r in rows]
    high=[];factor=1
    for k,radix in enumerate(RADIX):
        digits=[((r[1]>>6)//factor)%radix for r in rows]
        if any(digits) or RADIX==(3,)*7:high.append((k,[2*d for d in digits]))
        factor*=radix
    prev={k:v for k,v in high}
    last=2
    end=[2*(r[i]&3) for i in (2,3) for r in rows]
    def cost(x,y,parked):
        addr=A+((22,) if len(y)==256 else ())
        if len(x)<len(y): x=x*2
        n=last if not any(v&1 for v in x) else 3
        g=Gates()
        load(g,addr,list(range(34-n,34)),[(l^r)>>(3-n) for l,r in zip(x,y)],parked)
        return sum(l.split()[0] in ("CCX","CSWAP") for l in g.rows)
    first={k:cost(low,v,False) for k,v in high}
    edge={(k,j):cost(v,u,True) for k,v in high for j,u in high if k!=j}
    final={k:cost(v,end,False) for k,v in high}
    keys=tuple(prev)
    def value(perm):
        return first[perm[0]]+sum(edge[p,q] for p,q in zip(perm,perm[1:]))+final[perm[-1]]
    if len(keys)>9:raise ValueError("use DP for 10+ active slices")
    val,ids=min((value(p),p) for p in itertools.permutations(keys))
    ds={"natural":keys,"optimal_active":ids,"natural_paid":value(keys),
        "optimal_paid":val,"paid_saving":value(keys)-val,"first":first,
        "edge":{f"{k},{j}":v for (k,j),v in edge.items()},"last":final,
        "full_order":list(ids)+[i for i in range(len(RADIX)) if i not in ids]}
    a.out.write_text(json.dumps(ds,indent=2)+"\n")
if __name__=="__main__":main()

