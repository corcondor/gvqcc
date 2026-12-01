#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Independent reproduction of the first temporal Z4 candidate; rejected on holdout.
Original builder Syed Asad Ali; maoxin123, Elias T.-H. Shieh/team, Mizero.
Retain inherited Apache-2.0 NOTICE and LICENSE. No submission."""
import base64,lzma,json,sys,collections
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(ROOT/'r3262_maoxin36'),str(ROOT/'mizero_joint_phase_functional_rank'),str(ROOT/'joint_phase_causal_rank')]
from build_deferred import read,write,sha,reconstruct
from merge import DONOR_B64
from reproduce import fuse
from audit import Run
SOURCE='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
A,B=10759,11503
def inputs(n,seed):
    rng=np.random.default_rng(seed)
    return np.concatenate([np.arange(1,n//8+1,dtype=np.uint32),rng.integers(1,3133453,n-n//8,dtype=np.uint32)])
class Basis:
    def __init__(self):self.d={};self.mask=0;self.terms=[]
    def proj(self,x):
        t=0
        while y:=x&self.mask:
            j=y.bit_length()-1;z,r=self.d[j];x^=z;t^=r
        return x,t
    def add(self,x,label):
        z,t=self.proj(x)
        if not z:return
        j=z.bit_length()-1;self.d[j]=(z,t^(1<<len(self.terms)));self.mask|=1<<j;self.terms.append(label)
    def solve(self,x):
        r,t=self.proj(x)
        if r:return None
        return [w for i,w in enumerate(self.terms) if t>>i&1]
def add(l,h,k,j):return l^k,h^j^(l&k)
def scan(raw,n=8192,seed=5119,unmask=False,extension=800):
    h,_,rows=read(raw);r=Run(inputs(n,seed),seed,h[3]);snap=[];ga=f1=f2=0
    for i,o in enumerate(rows):
        if i==A:
            ga=r.F if unmask else r.b[o[3]];f1=ga
            for w in o[1]:f1&=r.q[w]
        if i==B:
            f2=ga
            for w in o[1]:f2&=r.q[w]
        if A<=i<=B+extension and len(r.stack)==1 and (not snap or r.q!=snap[-1][1]):snap.append((i,r.q[:]))
        if i>B+extension:break
        r.step(o)
    target=f1^f2;lin={};lift=Basis();cols=set();labels=[];relations=0;chosen=None
    def phase(v,cl,ch):
        nonlocal chosen
        if not v:return
        before=len(lift.terms);lift.add(v,(cl,ch))
        if before==len(lift.terms):return
        sol=lift.solve(target)
        if sol is not None:
            x=y=0
            for u,w in sol:x,y=add(x,y,u,w)
            chosen=(x,y)
    for i,q in snap:
        for w,z in enumerate(q):
            z&=ga
            if not z or z in cols:continue
            cols.add(z);k=len(labels);labels.append((i,(w,)));cl,ch=1<<k,0;l,hi=z,0
            while l:
                p=l.bit_length()-1
                if p not in lin:lin[p]=(l,hi,cl,ch);break
                u,v,x,y=lin[p];l,hi=add(l,hi,u,v);cl,ch=add(cl,ch,x,y)
            if not l:relations+=1;phase(hi,cl,ch)
            phase(z,0,1<<k)
            if chosen:break
        if chosen:break
        if i%4==0:
            for w,z in enumerate(q):
                for k0,y in enumerate(q[:w]):
                    v=z&y&ga
                    if not v or v in cols:continue
                    cols.add(v);k=len(labels);labels.append((i,(k0,w)));phase(v,0,1<<k)
                    if chosen:break
                if chosen:break
        if chosen:break
    terms=None
    if chosen:
        x,y=chosen;terms=[];z=x|y
        while z:
            k=(z&-z).bit_length()-1;z^=1<<k;i,w=labels[k];coef=((x>>k)&1)+2*((y>>k)&1)
            assert len(w)==1 or coef==2;terms.append((i,w,coef))
    return {'a':A,'b':B,'n':n,'seed':seed,'unmask':unmask,'guard':ga.bit_count(),'target_weight':target.bit_count(),'linear_rank':len(lin),'phase_rank':len(lift.terms),'columns':len(cols),'relations':relations,'fit':terms}
def emit(raw,fit):
    h,regs,rows=read(raw);m,n=h[3],h[3]+1;ed=collections.defaultdict(list)
    oa,ob=rows[A],rows[B]
    ed[A].append((194,(),m,oa[3],None))
    ed[B].extend([(194,(),n,m,None),(194,(),n,ob[3],None),(ob[0],ob[1],None,n,None)])
    for i,w,k in fit:
        if len(w)==1 and k in (1,3):ed[i].append((147,w,None,m,(k*(1<<126)).to_bytes(16,'little')))
        elif k==2:ed[i].append(((16,32)[len(w)-1]|128,w,None,m,None))
        else:raise ValueError((i,w,k))
    out=[]
    for i,o in enumerate(rows):
        out.extend(ed[i])
        if i not in (A,B):out.append(o)
    result=write(h,regs,out);assert read(result)[2]==out;return result
def evaluate(raw,xs,seed):
    h,_,rows=read(raw);r=Run(xs,seed,h[3]);initial=r.q[:];lo=hi=paid=0;angles=[]
    for o in rows:
        op,w,m,c,ang=o;k=op&127;g=r.stack[-1] if c is None else r.stack[-1]&r.b[c]
        if k in (48,49,50):paid+=g.bit_count()
        if k==19:
            v=int.from_bytes(ang,'little');z=g&r.q[w[0]]
            if v%(1<<126)==0:
                l=z if (v>>126)&1 else 0;lo,hi=add(lo,hi,l,z if (v>>126)&2 else 0)
            else:angles.append((ang,z))
        r.step(o)
    rest=0
    for a,b in zip(initial,r.q):rest|=a^b
    return rest,lo,hi^r.sign,angles,paid
def paired(raw,new,n,seed):
    xs=inputs(n,seed);u=evaluate(raw,xs,seed);v=evaluate(new,xs,seed);rot=0
    for (a,p),(b,q) in zip(u[3],v[3],strict=True):assert a==b;rot|=p^q
    return {'n':n,'seed':seed,'restore':(u[0]|v[0]).bit_count(),'phase':((u[1]^v[1])|(u[2]^v[2])).bit_count(),'rotation':rot.bit_count(),'base_paid':u[4],'candidate_paid':v[4]}
if __name__=='__main__':
    raw=fuse(reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True))));assert sha(raw)==SOURCE
    r=scan(raw);assert r['linear_rank']==45 and r['phase_rank']==883 and len(r['fit'])==110,r
    d=emit(raw,r['fit']);assert sha(d)=='b3c2bcac3599df2960ea7c4df4befa241b9f11d32c0d72d48a512ff1d3e3f5c1'
    p=paired(raw,d,32768,77841);assert p['phase']==417 and p['restore']==p['rotation']==0,p
    result={'source':SOURCE,'candidate':sha(d),'training':r,'holdout':p,'accepted':False}
    Path('z4_reproduction.json').write_text(json.dumps(result,indent=2));print(json.dumps({'source':SOURCE,'candidate':sha(d),'holdout':p,'accepted':False}))
