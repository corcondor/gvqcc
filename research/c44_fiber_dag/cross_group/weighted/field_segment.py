"""Move between aligned rank-44 factorizations, retaining a one-body feasible bracket."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from variational import Model,load_seed

def solve(feasible,free,reference,out):
    m=Model(feasible,reference)
    a,b=m.Y,m.d
    c,d=load_seed(m,free)
    for k in range(m.r):
        rotation,_=la.orthogonal_procrustes(c[k],a[k])
        c[k]=c[k]@rotation
        d[k]=d[k]@rotation
    def state(t):
        return (1-t)*a+t*c,(1-t)*b+t*d
    def metrics(t):
        w,h=state(t)
        e1,*_,gap=m.one(w,h);e2,_=m.two(w)
        return dict(t=t,e1=1000*np.sqrt(max(e1,0)),e2=1000*np.sqrt(max(e2,0)),gap=gap)
    out.mkdir(exist_ok=True,parents=True)
    grid=[metrics(t)for t in np.linspace(0,1,31)]
    target=19.99999
    for i in range(30):
        aa=grid[i];bb=grid[i+1]
        if (aa['e1']<=target)==(bb['e1']<=target):continue
        l,r=aa,bb
        for step in range(30):
            mid=metrics((l['t']+r['t'])/2)
            if (mid['e1']<=target)==(l['e1']<=target):l=mid
            else:r=mid
        grid.extend([l,r])
    best=min((v for v in grid if v['e1']<=target and v['gap']>3.914898),key=lambda v:v['e2'])
    m.save(out/'submission.npz',*state(best['t']))
    (out/'segment.json').write_text(json.dumps(dict(best=best,grid=grid),indent=2))
    print(best,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('feasible','free','reference','out'):p.add_argument(k,type=Path)
    a=p.parse_args();solve(a.feasible,a.free,a.reference,a.out)
