"""Collapse dyadic curvature address ranges only if both charts keep error within tolerance."""
import numpy as np, json,math,hashlib
from pathlib import Path
import kickmix as km
import joint, run_curve
from fit_curve import D,B,S,H,masked
from fit_shared import ref
from pruned_lut import lut

def candidate(o,tar):
    idx=(S-1)//2
    P=np.arange(-52,3)
    ok=np.ones((64,len(P)),np.bool_)
    cost=np.zeros_like(ok,dtype=np.float64)
    For=[]
    for c in o['charts']:
        orig=(c['A0']+D*c['A1']*2.**-21)*2.**-10
        sh=sum(s*(D>>k) for s,k in c['slopes'])
        truth,tol=ref(c['j'])
        orders=[np.flatnonzero(idx==i) for i in range(64)]
        for i,ii in enumerate(orders):
            bb=D[ii][None,:]; ww=sh[ii][None,:]+P[:,None]
            image=orig[ii][None,:]+(bb*ww+masked(bb[0],ww,o['cut']))*H
            er=(abs(image-truth[ii][None,:])/tol[ii][None,:]).max(axis=1)
            good=(abs(ww).max(axis=1)<4096)&(er<=tar)
            ok[i]&=good;cost[i]=np.maximum(cost[i],er)
        For.append((sh,orig,truth,tol))
    if not np.all(ok.any(axis=1)):return []
    def tree(a,b):
        pos=np.flatnonzero(ok[a:b].all(axis=0))
        if len(pos):
            w=pos[cost[a:b,pos].max(axis=0).argmin()]
            return [int(P[w])]*(b-a)
        m=(a+b)//2
        return tree(a,m)+tree(m,b)
    out=tree(0,64)
    M=np.take(out,idx)
    score=[]
    for sh,orig,y,tol in For:
        w=M+sh;e=abs((orig+(D*w+masked(D,w,o['cut']))*H)-y)
        score.append(float((e/tol).max()))
    return dict(o,table=out,pruning_target=tar,post_prune_ratio=max(score))

if __name__=='__main__':
    o=json.load(open('curve_fit.json')); root=Path('artifacts');rr=[]; trials=[]
    joint.lut=lut
    for i in (15,18):
        for val in (.85,.9,.93,.95,.97,.98,.99):
            a=candidate(o[i],val)
            if not a:continue
            c,off=run_curve.build(a,True,'add')
            k=run_curve.test(c,a,off,1,True)
            h=(k['width_times_C'],i,val)
            trials.append(h);rr.append((h,a))
            print(i,val,k['paid'],k['fine_rotations'],k['width_times_C'],flush=True)
    h,a=min(rr,key=lambda s:s[0])
    c,off=run_curve.build(a,True,'add')
    f=root/'curvature_pruned.kmb'; c.to_file(f,'kmb');c=km.Circuit.from_file(f,format='kmb')
    k=run_curve.test(c,a,off)
    k.update(base_case=h[1],name=f.name,bytes=f.stat().st_size,ops=len(c),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),pruning_target=h[2])
    (root/'pruned_receipt.json').write_text(json.dumps(k,indent=2)+'\n')
    (root/'pruned_config.json').write_text(json.dumps(a,indent=2)+'\n')
    (root/'pruned_trials.json').write_text(json.dumps(trials,indent=2)+'\n')
    print(k,flush=True)
