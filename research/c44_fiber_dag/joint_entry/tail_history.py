"""Full reachable value-span over both bank endpoints for the truncated final 3-address cell."""
from pathlib import Path
import sys,argparse,json
import numpy as np
from triple import canon

def solve(p,v):
    tag=0
    while v:
        item=p.get(v.bit_length()-1)
        if item is None:return None
        y,t=item;v^=y;tag^=t
    return tag

def main(a):
    sys.path[:0]=[str(a.history),str(a.solver),str(a.base)]
    from history_transport import factors
    from verify_flexible import targets
    words=np.load(a.family/'submission.npz')['angle_words'];T=targets(words);rows=[]
    for k in range(15):
        n,reps,tab=factors(a.family,k);base=len(tab);cols=list(tab)+[x|(y<<n)for x,y in zip(T[k],T[k+1])]
        basis=canon([(f,1<<i) for i,f in enumerate(cols)]);p={x.bit_length()-1:(x,t)for x,t in basis}
        matches=[];ranks=[]
        for v in range(1,8):
            bits=v<<1216;request=bits|(bits<<n);coef=solve(p,request)
            if coef is not None:matches.append(dict(mask=v,certificate=hex(coef)))
            ranks.append(len(canon([(x,t)for x,t in basis]+[(request,0)])))
        rows.append(dict(bank=k,history=base-12,all_value_rank=len(p),after_add=ranks,matches=matches))
        print(k,len(p),ranks,[r['mask'] for r in matches],flush=True)
    a.output.write_text(json.dumps(rows,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for arg in ('family','history','solver','base','output'):p.add_argument('--'+arg,type=Path,required=True)
 main(p.parse_args())
