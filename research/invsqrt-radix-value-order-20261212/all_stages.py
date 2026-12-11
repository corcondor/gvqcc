#!/usr/bin/env python3
"""Exact DP over lookup-transition cost, with fixed stage boundaries."""
import argparse,itertools,json
from pathlib import Path
from functools import cache
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("table",type=Path);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    from narrow import A,Gates,FULL,RADIX,load
    rows=json.loads(a.table.read_text())
    init=("init",0,tuple([0]*128))
    const=[("C",s,tuple((r[0]>>s)&7 for r in rows)) for s in range(0,30,3)]
    binary=[] if FULL else [("B",s,tuple((r[1]>>s)&7 for r in rows)) for s in (0,3)]
    rd=[];w=1
    for k,r in enumerate(RADIX):
        v=tuple(2*(((p[1]>>(0 if FULL else 6))//w)%r) for p in rows)
        if any(v) or RADIX==(3,)*7:rd.append(("R",k,v))
        w*=r
    quad=[("Q",s,tuple(2*((r[i]>>s)&3) for i in (2,3) for r in rows)) for s in range(0,10,2)]
    groups=[x for x in (const,binary,rd,quad) if x]
    finish=("finish",0,tuple([0]*256))
    @cache
    def cost(x,y,parked):
        old,new=x[2],y[2]
        if len(old)<len(new):old=old*2
        n=3 if y[0] in ("C","B") or any(v&1 for v in old) else 2
        addr=A+((22,) if len(new)==256 else ())
        g=Gates();load(g,addr,list(range(34-n,34)),[(u^v)>>(3-n) for u,v in zip(old,new)],parked)
        return sum(l.split()[0] in ("CCX","CSWAP") for l in g.rows)
    # State = already ordered nodes of this stage plus last node index.
    # Values contain exact paid and selected order across completed stages.
    prior={init:(0,())}
    for group in groups:
        tbl={}
        for i,v in enumerate(group):
            tbl[1<<i,i]=min((c+cost(u,v,False),order+((v[0],v[1]),)) for u,(c,order) in prior.items())
        for m in range(1,1<<len(group)):
            for i,v in enumerate(group):
                if (m,i) not in tbl:continue
                c,ord_=tbl[m,i]
                for j,z in enumerate(group):
                    if m>>j&1:continue
                    key=m|(1<<j),j
                    cand=(c+cost(v,z,z[0]=="R"),ord_+((z[0],z[1]),))
                    if key not in tbl or cand<tbl[key]:tbl[key]=cand
        prior={u:tbl[(1<<len(group))-1,j] for j,u in enumerate(group)}
    val,ords=min((c+cost(u,finish,False),order) for u,(c,order) in prior.items())
    flat=[init]+[u for g in groups for u in g]+[finish]
    nat=sum(cost(u,v,u[0]==v[0]=="R") for u,v in zip(flat,flat[1:]))
    out=dict(natural_paid=nat,optimal_paid=val,paid_saving=nat-val)
    for k in ("C","B","R","Q"):out[k]=[s for label,s in ords if label==k]
    out["R"] += [i for i in range(len(RADIX)) if i not in out["R"]]
    a.out.write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":main()

