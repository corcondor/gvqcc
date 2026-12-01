#!/usr/bin/env python3
"""Counterfactual reset-cone debt rank on exact c04 and #466.
Independent sampled histories; not the official verifier. Original builder
Syed Asad Ali, maoxin123, Elias T.-H. Shieh/team and Mizero; inherited Apache-2.0 NOTICE.
"""
import base64,lzma,json,sys,random,collections
from pathlib import Path
from copy import copy
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(ROOT/'r3262_maoxin36'),str(ROOT/'mizero_joint_phase_functional_rank')]
from build_deferred import read,reconstruct,sha
from merge import DONOR_B64
from reproduce import fuse
def cones(rows):
    scopes=[];stack=[]
    for op,w,m,c,a in rows:
        if op==129:stack.append(c)
        scopes.append(frozenset(stack+([c] if c is not None else [])))
        if op==1:stack.pop()
    hits=[]
    for i,(op,w,m,c,a) in enumerate(rows):
        if op&127!=49:continue
        src=scopes[i];d=1<<w[2]
        for j in range(i+1,min(i+6000,len(rows))):
            u,v,k,b,_=rows[j];t=u&127;active=scopes[j]<=src
            if t in (64,65,66,80) and k in src:break
            if t==80 and d>>v[0]&1:
                if not active:break
                d^=1<<v[0]
            elif t==19 and any(d>>q&1 for q in v):break
            elif t in (33,49) and any(d>>q&1 for q in v[:-1]):
                if t==49 or not active:break
                d^=1<<v[-1]
            elif t in (34,50) and any(d>>q&1 for q in v):
                if t==50:break
                if ((d>>v[0])^(d>>v[1]))&1:
                    if not active:break
                    d^=(1<<v[0])|(1<<v[1])
            if not d:
                if t==80:
                    cc=[l for l in range(j+1,min(j+18,len(rows))) if rows[l][3]==k and rows[l][0]&127==32]
                    if len(cc)==1:hits.append((i,cc[0],tuple(sorted(src))))
                break
    for i,(op,w,m,c,a) in enumerate(rows):
        if op&127==48:hits.append((i,i,tuple(sorted(scopes[i]))))
    return sorted(hits)
class Run:
    def __init__(self,xs,seed,nb):
        self.N=len(xs);self.F=(1<<self.N)-1
        self.q=[int.from_bytes(np.packbits((xs>>i)&1,bitorder='little').tobytes(),'little') for i in range(22)]+[0]*14
        self.b=[0]*nb;self.stack=[self.F];self.rot=[];self.sign=0;self.seed=seed;self.occ=collections.Counter()
    def clone(self):
        z=copy(self);z.q=self.q[:];z.b=self.b[:];z.stack=self.stack[:];z.rot=self.rot[:];z.occ=self.occ.copy();return z
    def step(self,row):
        op,w,m,c,a=row;t=op&127;q=self.q;b=self.b;g=self.stack[-1] if c is None else self.stack[-1]&b[c]
        if op==129:self.stack.append(g)
        elif op==1:self.stack.pop()
        elif t in (17,33,49):
            for i in w[:-1]:g&=q[i]
            q[w[-1]]^=g
        elif t in (34,50):
            if t==50:g&=q[w[0]]
            x,y=w[-2:];z=g&(q[x]^q[y]);q[x]^=z;q[y]^=z
        elif t==80:
            self.occ[m]+=1;coin=random.Random((self.seed<<40)+(m<<16)+self.occ[m]).getrandbits(self.N)
            self.sign^=g&coin&q[w[0]];q[w[0]]&=~g;b[m]=(b[m]&~g)^(g&coin)
        elif t==64:b[m]&=~g
        elif t==65:b[m]|=g
        elif t==66:b[m]^=g
        elif t==19:self.rot.append(g&q[w[0]])
        elif t in (0,16,32,48):
            for i in w:g&=q[i]
            self.sign^=g
        else:raise ValueError(op)
def scan(raw,N,seed):
    h,_,rows=read(raw);cs=cones(rows);starts={i:(k,g) for i,k,g in cs};rng=np.random.default_rng(seed)
    xs=np.concatenate([np.arange(1,N//8+1,dtype=np.uint32),rng.integers(1,3133453,N-N//8,dtype=np.uint32)])
    r=Run(xs,seed,h[3]);out=[];writes=collections.defaultdict(list)
    for i,row in enumerate(rows):
        op,w,m,c,a=row
        if i in starts:
            k,gs=starts[i];g=r.stack[-1] if c is None else r.stack[-1]&r.b[c]
            if g and k==i:
                d=g
                for t in w:d&=r.q[t]
                out.append((i,k,gs,g,d))
            elif g:
                u,v=r.clone(),r.clone()
                for l in range(i,k+1):
                    u.step(rows[l])
                    if l not in (i,k):v.step(rows[l])
                if u.q==v.q and u.b==v.b and u.rot==v.rot and u.stack==v.stack and not((u.sign^v.sign)&~g):
                    out.append((i,k,gs,g,u.sign^v.sign))
        if m is not None:writes[m].append(i)
        r.step(row)
    basis={}
    for i,k,gs,g,d in out:
        while d:
            j=d.bit_length()-1
            if j not in basis:basis[j]=d;break
            d^=basis[j]
    st=collections.Counter()
    for j,(i2,k2,s2,g2,d2) in enumerate(out):
        for i1,k1,s1,g1,d1 in out[:j]:
            if k1>=i2:continue
            st['disjoint']+=1;g=g1&g2
            if not g:st['exclusive']+=1;continue
            st['overlap']+=1
            causal=not any(i1<=w<=k2 for x in set(s1+s2) for w in writes[x])
            if causal:st['causal']+=1
            if not((d1^d2)&g):st['equal_overlap']+=1
    return dict(lanes=N,seed=seed,structural=len(cs),local=len(out),rank=len(basis),pairs=dict(st))
if __name__=='__main__':
    raw=reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True)))
    new=fuse(raw);report={}
    for data in (raw,new):
        panels=[scan(data,n,s) for n,s in [(8192,5123),(32768,59011),(65536,88331),(131072,11421)]]
        assert all(not p['pairs'].get('equal_overlap') for p in panels)
        assert panels[0]['rank']==panels[0]['local'] and panels[-1]['rank']==panels[-1]['local']
        report[sha(data)]=panels
    print(json.dumps(report,indent=2));Path('causal_rank.json').write_text(json.dumps(report,indent=2))
