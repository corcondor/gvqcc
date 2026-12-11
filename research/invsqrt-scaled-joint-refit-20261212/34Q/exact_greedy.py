#!/usr/bin/env python3
"""Work on the true cost, not on a fixed error floor; permit coordinated angle drops."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from batch_joint import D,W,E,T,P,n,score,bm,emit,exact

def main(a):
    a.out.mkdir(exist_ok=True,parents=True)
    delta=np.zeros_like(W); e=E.copy()
    cur=score(len(D),int((T-np.abs(e)).min()));R=len(D)
    active=set(map(int,D)); history=[]; iters=[]
    # A removal of these small terms cannot wrap an already-valid phase.
    for it in range(a.iterations):
        sl=T-np.abs(e); g=int(sl.min())
        I=np.unique(np.r_[np.argpartition(sl,8191)[:8191],np.arange(0,n,3101)])
        top=np.array(sorted(active,key=lambda j:abs(int(W[j])))[:150])
        G=bm(I,top).T.astype(np.int64)
        est=[]
        for i,j in enumerate(top):
            w=int(W[j]);p=e[I]-w*G[i];est.append((score(R-1,int((T[I]-np.abs(p)).min())),(int(j),)))
        # Pair scan substitutes 5K cheaply ranked two-term candidates; exact
        # verification afterwards covers all legal inputs.
        for i,k in itertools.combinations(range(min(75,len(top))),2):
            s=int((T[I]-np.abs(e[I]-W[top[i]]*G[i]-W[top[k]]*G[k])).min())
            est.append((score(R-2,s),(int(top[i]),int(top[k]))))
        est.sort()
        best=None
        checked=0
        for sc,js in est[:100]:
            if sc>=cur-1e-8 or (best and sc>=best[0]-1e-8):break
            dd=delta.copy();dd[list(js)]=-W[list(js)]
            # Apply only the changed packed columns, vectorized check.
            trial=e.copy()
            for j in js:
                mask=np.unpackbits(P[j],bitorder='little',count=n).view(bool)
                np.add(trial,-W[j],out=trial,where=mask)
            g2=int((T-np.abs(trial)).min());C=score(R-len(js),g2);checked+=1
            if C<cur-1e-8 and (not best or C<best[0]):best=C,js,g2,dd,trial
        iters.append(dict(iter=it,attempted=len(est),exact=checked))
        if not best:break
        cur,js,g2,delta,e=best;R-=len(js);active.difference_update(js)
        history.append(dict(drops=js,rotations=R,margin=g2,cost=cur))
        print(it,js,R,g2,cur,flush=True)
    rec=dict(parent=str(a.parent.name),history=history,iterations=iters)
    if history:
        f=a.out/f'candidate_{R}.kmb';rec.update(file=f.name,sha256=emit(a.parent,delta,f))
        (a.out/'delta.json').write_text(json.dumps(delta.tolist())+'\n')
    (a.out/'greedy.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--iterations',type=int,default=55);main(p.parse_args())
