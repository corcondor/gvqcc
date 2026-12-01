#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Pinned #466 backward perturbation screen. Bounded, sampled, not a proof of optimality."""
import argparse,bisect,collections,hashlib,json,random,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r3262_maoxin36'))
from build_deferred import read,write
BASE='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
class Basis:
    def __init__(self):self.d={};self.mask=0;self.terms=[]
    def proj(self,x):
        t=0
        while y:=x&self.mask:
            j=y.bit_length()-1;z,r=self.d[j];x^=z;t^=r
        return x,t
    def add(self,x,label):
        z,t=self.proj(x)
        if z:
            j=z.bit_length()-1;self.d[j]=(z,t^(1<<len(self.terms)));self.mask|=1<<j;self.terms.append(label)
    def solve(self,x):
        r,t=self.proj(x)
        return None if r else [w for i,w in enumerate(self.terms) if t>>i&1]
def trace(rows,nb,lanes,seed):
    rng=np.random.default_rng(seed);xs=np.concatenate([np.arange(1,lanes//8+1,dtype=np.uint32),rng.integers(1,3133453,lanes-lanes//8,dtype=np.uint32)])
    F=(1<<lanes)-1
    q=[int.from_bytes(np.packbits((xs>>i)&1,bitorder='little').tobytes(),'little') for i in range(22)]+[0]*14
    initial=q[:];b=[0]*nb;stack=[F];occ=collections.Counter()
    snap=[];guards=[];depth=[];hist=collections.defaultdict(list);paid=0
    for i,(op,w,m,c,ang) in enumerate(rows):
        k=op&127;g=stack[-1] if c is None else stack[-1]&b[c]
        snap.append(tuple(q));guards.append(g);depth.append(len(stack))
        if k in (48,49,50):paid+=g.bit_count()
        if op==129:stack.append(g)
        elif op==1:stack.pop()
        elif k in (17,33,49):
            for s in w[:-1]:g&=q[s]
            q[w[-1]]^=g
        elif k in (34,50):
            if k==50:g&=q[w[0]]
            a,t=w[-2:];d=g&(q[a]^q[t]);q[a]^=d;q[t]^=d
        elif k==80:
            occ[m]+=1;coin=random.Random(((seed+7)<<40)+(m<<16)+occ[m]).getrandbits(lanes)
            q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
        elif k==64:b[m]&=~g
        elif k==65:b[m]|=g
        elif k==66:b[m]^=g
        elif k in (0,16,19,32,48):pass
        else:raise ValueError(op)
        if m is not None:hist[m].append((i+1,b[m]))
    snap.append(tuple(q));assert q==initial and len(stack)==1
    return F,snap,guards,depth,hist,paid
def screen(rows,tr,horizon,mode):
    F,snap,guards,depth,hist,paid=tr
    stats=collections.Counter();found=[]
    for j,(op,w,m,c,ang) in enumerate(rows):
        k=op&127
        if k not in (49,50) or depth[j]!=1:continue
        g=guards[j];q=snap[j];s,t,u=w
        P=g&q[s]&q[t] if k==49 else g&q[s]&(q[t]^q[u])
        if not P:continue
        d={u:P} if k==49 else {t:P,u:P}
        stats['gates']+=1;phase=0;lastkey=None
        goal=F;written=0
        if mode=='conditional':
            if c is None:continue
            goal=g;changes=hist[c];ix=bisect.bisect_right(changes,(j,2*F))-1
            written=changes[ix][0] if ix>=0 else 0
        for i in range(j-1,max(-1,j-horizon-1),-1):
            v,w0,_,_,_=rows[i];k0=v&127;g0=guards[i];q=snap[i];qa=snap[i+1]
            def get(k):return d.get(k,0)
            def flip(k,z):
                if z:
                    z^=d.get(k,0)
                    if z:d[k]=z
                    else:d.pop(k,None)
            if mode=='pair' and k0 in (49,50):
                a,b,t=w0
                pp=g0&q[a]&q[b] if k0==49 else g0&q[a]&(q[b]^q[t])
                need=({t:pp} if k0==49 else {b:pp,t:pp}) if pp else {}
                if need and need==d:found.append(dict(start=i,end=j,phase_errors=phase.bit_count()))
            if k0==80:
                if get(w0[0])&g0:stats['hmr_barrier']+=1;break
            elif k0==19:
                if get(w0[0])&g0:stats['rot_barrier']+=1;break
            elif k0 in (0,16,32,48):
                if any(k in d for k in w0):
                    old=new=g0
                    for k in w0:old&=q[k];new&=q[k]^get(k)
                    phase^=old^new
            elif k0==33:
                a,t=w0;flip(t,g0&get(a))
            elif k0==49:
                a,b,t=w0
                if a in d or b in d:flip(t,g0&(((q[a]^get(a))&(q[b]^get(b)))^(q[a]&q[b])))
            elif k0==34:
                a,t=w0;z=g0&(get(a)^get(t));flip(a,z);flip(t,z)
            elif k0==50:
                a,b,t=w0
                if a in d or b in d or t in d:
                    z=g0&(((qa[a]^get(a))&((qa[b]^get(b))^(qa[t]^get(t))))^(qa[a]&(qa[b]^qa[t])))
                    flip(b,z);flip(t,z)
            elif k0 in (1,17,64,65,66):pass
            else:raise ValueError(v)
            stats['cuts']+=1
            if mode=='conditional' and i<written:break
            if mode=='pair' or depth[i]!=1 or not d or (mode=='affine' and phase):continue
            if mode=='conditional' and any(delta&~goal for delta in d.values()):continue
            key=(tuple(d.items()),q)
            if key==lastkey:continue
            lastkey=key;B=Basis();B.add(goal,())
            for src,x in enumerate(q):
                if mode=='any' or src not in d:B.add(x&goal,(src,))
            fits={}
            for target,delta in d.items():
                fit=B.solve(delta)
                if fit is None:break
                fits[target]=fit
            else:
                found.append(dict(start=i,end=j,fit=fits,phase_errors=phase.bit_count(),kind=op,guard=c));stats['fits']+=1;break
    return dict(stats=dict(stats),found=found)
def main():
    p=argparse.ArgumentParser();p.add_argument('base',type=Path);p.add_argument('--lanes',type=int,default=8192);p.add_argument('--seed',type=int,default=673);p.add_argument('--horizon',type=int,default=1800);p.add_argument('--modes',nargs='+',default=['affine','conditional','any','pair']);p.add_argument('--receipt',type=Path,default=Path('transport.json'));a=p.parse_args()
    raw=a.base.read_bytes();assert hashlib.sha256(raw).hexdigest()==BASE
    h,r,rows=read(raw);assert write(h,r,rows)==raw and h[2]==36 and len(rows)==35306
    tr=trace(rows,h[3],a.lanes,a.seed);out=dict(baseline=BASE,lanes=a.lanes,seed=a.seed,horizon=a.horizon,baseline_mean_paid=tr[-1]/a.lanes,restoration_errors=0,results={})
    for mode in a.modes:
        out['results'][mode]=screen(rows,tr,a.horizon,mode);print(mode,out['results'][mode],flush=True)
    a.receipt.write_text(json.dumps(out,indent=2)+'\n')
    assert all(not x['found'] for x in out['results'].values()), 'new candidate: independent proof and full-domain replay required'
if __name__=='__main__':main()
