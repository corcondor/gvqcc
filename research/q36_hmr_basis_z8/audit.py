#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Reconstruct the exact integrated research baseline and audit measurement
basis and temporal three-T bridges. Finite screens, not an optimality proof.
Retain inherited NOTICE/LICENSE (Syed Asad Ali, maoxin123, Elias T.-H. Shieh
and team, Mizero Lucky Gall). No substitution or submission."""
import importlib.util,base64,lzma,itertools,collections,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location("integrated",ROOT/"kaggle36_integrated_guard/reproduce.py")
R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)
PIN="6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4"
FLAGS=(24,22,27,31,25,29,26);NEXT=28;CUT=35196
class Basis:
    def __init__(self):self.d={};self.mask=0
    def reduce(self,x):
        while y:=x&self.mask:x^=self.d[y.bit_length()-1]
        return x
    def add(self,x):
        x=self.reduce(x)
        if not x:return False
        p=x.bit_length()-1;self.d[p]=x;self.mask|=1<<p
        return True
def tail(raw,N,seed):
    h,_,rows=R.read(raw);rng=np.random.default_rng(seed)
    xs=np.concatenate((np.arange(1,N//2+1,dtype=np.uint32),rng.integers(1,3133453,N//2,dtype=np.uint32)))
    r=R.Run(xs,seed,h[3])
    for o in rows[:CUT]:r.step(o)
    q,F=r.q,r.F;H=len(FLAGS);cache={};stats=collections.Counter();opts={};groups=0
    for rem in range(1,1<<H):
        gone=[i for i in range(H) if rem>>i&1];removed=[FLAGS[i] for i in gone]
        U=[i for i in range(36) if i not in removed and q[i] not in (0,F)]
        B=Basis();B.add(F)
        for i in U:B.add(q[i])
        for i,j in itertools.combinations(U,2):B.add(q[i]&q[j])
        cache[rem]={i:B.reduce(q[FLAGS[i]]) for i in gone}
    for state in range(1<<H):
        live=[i for i in range(H) if not state>>i&1]
        for k in range(1,min(3,len(live))+1):
            for S in itertools.combinations(live,k):
                mask=sum(1<<i for i in S);rem=state|mask;rs=cache[rem]
                b=Basis()
                for i in S:b.add(rs[i])
                stats["groups"]+=1;stats[f"rank_deficit_{k}"]+=k-len(b.d)
                chosen=[];mat=Basis()
                for m in range(1,1<<k):
                    v=0
                    for j,i in enumerate(S):
                        if m>>j&1:v^=rs[i]
                    if not v and mat.add(m):chosen.append((m,0))
                if chosen:groups+=1
                for j,i in enumerate(S):
                    if i+1<H and rem>>(i+1)&1:continue
                    nxt=FLAGS[i+1] if i+1<H else NEXT;a,b=2*i+2,2*i+3
                    assert q[FLAGS[i]]==q[nxt]&~q[a]&~q[b]&F
                    if mat.add(1<<j):chosen.append((1<<j,1))
                if len(chosen)==k:opts[state,mask]=sum(z[1] for z in chosen)
    dp={0:0}
    for state in range(1<<H):
        if state not in dp:continue
        for (s,m),v in opts.items():
            if s==state:dp[s|m]=min(dp.get(s|m,1000),dp[s]+v)
    return dict(N=N,seed=seed,stats=dict(stats),nullspace_groups=groups,best=dp.get((1<<H)-1))
def make_x(N,seed):
    rng=np.random.default_rng(seed);low=np.arange(1,min(4097,N//4+1),dtype=np.uint32)
    counts=N-len(low);arr=[low]
    for p in range(10,22):
        k=counts//12 if p<21 else counts-11*(counts//12)
        arr.append(rng.integers(1<<p,min(1<<(p+1),3133453),size=k,dtype=np.uint32))
    return np.concatenate(arr)
def bridge(raw,N,seed):
    h,_,rows=R.read(raw);xs=make_x(N,seed);runs=[R.Run(xs,seed+j,h[3]) for j in range(3)]
    r,s,u=runs;F=r.F;target={};snap=[];last=None;lastwrite={};starts={};guards={}
    for i,o in enumerate(rows):
        op,w,m,c,_=o
        if op&127==48 and c is not None and len(r.s)==1:
            starts[i]=lastwrite.get(c,-1)+1;guards[i]=r.b[c];vs=[]
            for v in runs:
                f=F
                for a in w:f&=v.q[a]
                vs.append(f)
            if vs[0]==vs[1]==vs[2]:target[i]=vs[0]
        if i>=9000 and len(r.s)==len(s.s)==len(u.s)==1:
            q=tuple(v if v==s.q[j]==u.q[j] else None for j,v in enumerate(r.q))
            if last!=q:last=q;snap.append((i,q))
        if m is not None:lastwrite[m]=i
        for v in runs:v.step(o)
    assert all(not v.restore() for v in runs)
    D={};P={};seen=set()
    for i,q in reversed(snap):
        U={v:w for w,v in enumerate(q) if v not in (None,0,F)}
        for v,w in U.items():D.setdefault(v,(i,w,0));D.setdefault(F^v,(i,w,1))
        for (a,w),(b,z) in itertools.combinations(U.items(),2):
            k=(min(a,b),max(a,b))
            if k in seen:continue
            seen.add(k)
            for p in (0,1):
                for q0 in (0,1):
                    v=(a^(F if p else 0))&(b^(F if q0 else 0))
                    if v:P.setdefault(v,(i,w,p,z,q0))
    targets=[(i,-1,f,starts[i]) for i,f in target.items()]+[(i,j,target[i]^target[j],starts[i]) for i,j in itertools.combinations(target,2)]
    report=[];fits=[]
    for i,j,T,start in targets:
        V=[(v,p) for v,p in D.items() if p[0]>=start and (v&T)==T];checks=0;ans=[]
        for (a,aa),(b,bb) in itertools.combinations(V,2):
            if a&b!=T:continue
            checks+=1;p=P.get(a^b)
            if p is not None and p[0]>=start:
                ans.append((aa,bb,p))
                if len(ans)>=16:break
        report.append([i,j,start,len(V),checks,len(ans)]);fits.extend((i,j,a) for a in ans)
    return dict(N=N,seed=seed,linear=len(D),products=len(P),targets=report,fits=fits)
def main():
    c=R.reconstruct(lzma.decompress(base64.b64decode(R.DONOR_B64,validate=True)))
    assert R.sha(c)==R.C
    raw=R.prune(R.adapt(R.fuse(c)));assert R.sha(raw)==PIN
    t=[tail(raw,8192,41039),tail(raw,32768,44017)]
    assert all(a["stats"]=={"groups":1680,"rank_deficit_1":0,"rank_deficit_2":0,"rank_deficit_3":0} and a["best"]==7 for a in t)
    b=bridge(raw,4096,75531)
    assert b["linear"]==9758 and b["products"]==630795 and len(b["targets"])==15 and not b["fits"],b
    result=dict(source=PIN,baseline=R.stats(raw),tail=t,bridge=b,accepted=False,official=False)
    print(json.dumps(result,indent=2));Path("hmr_basis_z8_receipt.json").write_text(json.dumps(result,indent=2))
if __name__=="__main__":main()
