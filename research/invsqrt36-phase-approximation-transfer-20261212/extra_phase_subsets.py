"""Test all subsets of the three added phase-correction rotations."""
from argparse import ArgumentParser
from pathlib import Path
import itertools,json
import numpy as np
from phase_compare import capture,fit,apply,target,U
def main(a):
    p,l,r,w,B,z,s=capture(a.src);T,t=target(len(z));assert len(r)==36
    more=[j for j,(_,i,_) in enumerate(r) if 34292<i<34301]
    assert len(more)==3
    stat=[]
    for k in (3,2,1):
        for e in itertools.combinations(more,k):
            pay=w.copy();pay[list(e)]=0
            c=[i for i in range(36) if i not in e]
            b=apply(z,B,pay);rr=(b-T).view(np.int64)
            m,d,viol,rows=fit(rr,B[:,c],t)
            stat.append(dict(removed=list(e),remaining=len(c),phase_margin=m,phase_violations=viol,history=rows))
            a.out.write_text(json.dumps(dict(added=more,results=stat),indent=2)+'\n')
            print(stat[-1],flush=True)
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('src',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
