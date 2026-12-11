#!/usr/bin/env python3
"""All 528 fixed-spectrum pair merges, independent unrestricted per-input selector."""
import argparse,hashlib,itertools,json
from pathlib import Path
import numpy as np
from elide import PIN
from trace_kmb import km,replay,target,rotations,N,U

def interval(r,tol,ix,m):
    l=r-tol+m;h=r+tol-m
    one=(l>0)|(h<0)
    if not one.any():return dict(lo=None,hi=None,feasible=True)
    i=np.argmax(np.where(one,l,np.iinfo(np.int64).min))
    j=np.argmin(np.where(one,h,np.iinfo(np.int64).max))
    return dict(lo=int(l[i]),hi=int(h[j]),lower_x=int(ix[i]+1),upper_x=int(ix[j]+1),feasible=bool(l[i]<=h[j]))
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src));ls=str(c).splitlines();rs=rotations(ls)
    fixed,_,on,_=replay(c,ls,N,-1,{v[1] for v in rs})
    ticks=np.array([round(v[0]*(U//2)) for v in rs],dtype=np.int64)
    total=fixed.copy()
    for a,(_,i,_) in zip(ticks,rs):
        total+=on[i].astype(np.uint64)*np.uint64(int(a)%U)
    t,tol=target(N);err=(t-total).view(np.int64)
    # Choose tight candidates and spread a deterministic random sample over the range.
    tight=np.argpartition(tol-np.abs(err),4096)[:4096]
    ix=np.unique(np.r_[tight,np.arange(1<<12),np.random.default_rng(831).integers(0,N,8192)])
    aids=np.stack([on[i][ix] for _,i,_ in rs])
    fullxs=np.arange(N,dtype=np.uint32)
    rows=[]
    for j,k in itertools.combinations(range(len(rs)),2):
        tr=err[ix]+aids[j]*ticks[j]+aids[k]*ticks[k]
        row=dict(pair=[j,k],lines=[rs[j][1],rs[k][1]],circuits={})
        for name,m in (('cost_threshold',18872157),('positive_margin',1)):
            d=interval(tr,tol[ix],ix,m)
            d['checked_inputs']=len(ix)
            if d['feasible']:
                rr=err+on[rs[j][1]]*ticks[j]+on[rs[k][1]]*ticks[k]
                d=interval(rr,tol,fullxs,m);d['checked_inputs']=N
            row['circuits'][name]=d
        rows.append(row)
    totals={x:sum(r['circuits'][x]['feasible'] for r in rows) for x in rows[0]['circuits']}
    print(totals,flush=True)
    out.write_text(json.dumps(dict(parent=PIN,threshold=18872157,parent_margin_ticks=int((tol-np.abs(err)).min()),feasible_counts=totals,rows=rows),separators=(',',':'))+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
