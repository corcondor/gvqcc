#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact guarded Boolean-ring resynthesis on the byte-pinned #488 InvSqrt.
Opaque variables are conservative, not numerical guesses. Random signatures
only propose linear representations; equality is checked on every formal term
and its canonical classical BDD coefficient before emission.
"""
import bisect, collections, hashlib, importlib.util, json, random, sys
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('guard488',ROOT/'q36_hmr_exact_guard/reproduce.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
EXPECTED='4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'
M=3133452

def load():
    c=mod.cross
    official=c.reconstruct(c.lzma.decompress(c.base64.b64decode(c.DONOR_B64,validate=True)))
    assert mod.sha(official)==c.OFFICIAL
    orig=c.fuse(official);base=c.pr469.prune(orig);raw,_=c.merge(orig,base,'469')
    new,_=mod.emit(raw);assert mod.sha(new)==EXPECTED
    return official,new

def row(op,qs=(),bit=None,cond=None,ang=None):
    return (op|(128 if cond is not None else 0),tuple(qs),bit,cond,ang)

class Ring:
    def __init__(self,D,cap):
        self.D=D;self.cap=cap;self.next=22;self.memo={};self.c=collections.Counter()
        self.rng=random.Random(20261202+cap);self.maskfull=(1<<256)-1
        self.msig={0:self.maskfull};self.vsig={}
        self.bsig=lru_cache(maxsize=100000)(self._bsig)
        self.xb=lru_cache(maxsize=200000)(self._xb)
    def _xb(self,a,b):
        if a>b:return self.xb(b,a)
        if a==0:return b
        if a==b:return 0
        if a==1:return self.D.neg(b)
        va,la,ha=self.D.nodes[a];vb,lb,hb=self.D.nodes[b];v=max(va,vb)
        if va!=v:la=ha=a
        if vb!=v:lb=hb=b
        return self.D.node(v,self.xb(la,lb),self.xb(ha,hb))
    def _bsig(self,a):
        if a<2:return self.maskfull if a else 0
        v,l,h=self.D.nodes[a]
        if v not in self.vsig:self.vsig[v]=self.rng.getrandbits(256)
        t=self.vsig[v]
        return (self.bsig(l)&~t)|(self.bsig(h)&t)
    def sig(self,f):
        r=0
        for m,a in f.items():
            if m not in self.msig:self.msig[m]=self.rng.getrandbits(256)
            r^=self.msig[m]&self.bsig(a)
        return r
    def xor(self,a,b):
        r=a.copy()
        for m,k in b.items():
            v=self.xb(r.get(m,0),k)
            if v:r[m]=v
            else:r.pop(m,None)
        return r
    def masked(self,f,g):
        if g==1:return f
        if not g:return {}
        return {m:v for m,a in f.items() if (v:=self.D.and_(a,g))}
    def opaque(self,key,g=1):
        if key not in self.memo:
            if len(self.memo)>=4096:self.memo.clear()
            self.memo[key]=1<<self.next;self.next+=1;self.c['opaque']+=1
        return {self.memo[key]:g} if g else {}
    @staticmethod
    def key(f):return tuple(sorted(f.items()))
    def compact(self,f):
        if len(f)<=self.cap:return f
        return self.opaque(('state',self.key(f)))
    def mul(self,f,h,g=1):
        f=self.masked(f,g);h=self.masked(h,g)
        if not f or not h:return {}
        if f==h:return f
        if set(f)=={0}:return self.masked(h,f[0])
        if set(h)=={0}:return self.masked(f,h[0])
        def collapse():
            a,b=sorted((self.key(f),self.key(h)))
            return self.opaque(('product',a,b),g)
        if len(f)*len(h)>max(256,8*self.cap):return collapse()
        r={}
        for i,a in f.items():
            for j,b in h.items():
                z=self.D.and_(a,b)
                if z:
                    m=i|j;v=self.xb(r.get(m,0),z)
                    if v:r[m]=v
                    else:r.pop(m,None)
        return r if len(r)<=self.cap else collapse()
    def fit(self,p,q,g,exclude=()):
        if not p:return []
        self.c['span_queries']+=1
        fs=[(36,{0:g})]+[(i,self.masked(f,g)) for i,f in enumerate(q) if i not in exclude]
        fs=[(i,f) for i,f in fs if f]
        for i,f in fs:
            if p==f:self.c['exact_single']+=1;return [i]
        B={}
        for i,f in fs:
            v=self.sig(f);t=1<<i
            while v:
                k=v.bit_length()-1
                if k not in B:B[k]=(v,t);break
                z,u=B[k];v^=z;t^=u
        v=self.sig(p);t=0
        while v:
            k=v.bit_length()-1
            if k not in B:return None
            z,u=B[k];v^=z;t^=u
        r={};out=[]
        for i,f in fs:
            if t>>i&1:r=self.xor(r,f);out.append(i)
        if r==p:self.c['exact_span']+=1;return out
        self.c['rejected_signature']+=1
        # Signature rank can collapse on a rare guard. Never trust it.
        # Fall back to exact two-form equality on this cut.
        if len(fs)<=37:
            keys={self.key(f):i for i,f in fs}
            for i,f in fs:
                j=keys.get(self.key(self.xor(p,f)))
                if j is not None and i!=j:
                    self.c['exact_two']+=1;return [i,j]
        return None

def lower(A,q,k,w,g):
    if not g:return []
    if k==49:
        a,b,t=w;p=A.mul(q[a],q[b],g)
        f=A.fit(p,q,g,(t,))
        if f is not None:return [row(17,(t,)) if i==36 else row(33,(i,t)) for i in f]
    elif k==48:
        a,b,c=w;p=A.mul(A.mul(q[a],q[b],g),q[c],g)
        f=A.fit(p,q,g)
        if f is not None:return [row(0) if i==36 else row(16,(i,)) for i in f]
        for a,b,c in ((w[0],w[1],w[2]),(w[0],w[2],w[1]),(w[1],w[2],w[0])):
            f=A.fit(A.mul(q[a],q[b],g),q,g)
            if f is not None:
                return [row(16,(c,)) if i==36 or i==c else row(32,(i,c)) for i in f]
    elif k==50:
        a,u,v=w;p=A.mul(q[a],A.xor(q[u],q[v]),g)
        if p==A.masked(A.xor(q[u],q[v]),g):return [row(34,(u,v))]
        f=A.fit(p,q,g,(u,v))
        if f is not None:
            return [r for i in f for t in (u,v) for r in [row(17,(t,)) if i==36 else row(33,(i,t))]]
    return None

def guard_rows(rows,c):
    if c is None:return rows
    return [row(1,cond=c)]+rows+[row(1)]

def scan(raw,cap,split=0,do_lower=True):
    h,regs,rows=mod.read(raw);D,gs,ids=mod.guards(rows,h[3])
    A=Ring(D,cap);q=[{1<<i:1} if i<22 else {} for i in range(36)]
    b=[0]*h[3];recent=collections.deque(maxlen=128)
    changed={};gain=Fraction(0);sites=[];before=[];after=[];pressure=collections.Counter()
    fresh=h[3];first35=None
    for ix,((op,w,m,c,ang),g) in enumerate(zip(rows,gs,strict=True)):
        k=op&127
        z=sum(1<<j for j,f in enumerate(q) if not f);before.append(z)
        need=36-z.bit_count()+len({j for j in w if z>>j&1})
        pressure[need]+=1
        if need>35 and first35 is None:first35=ix
        if do_lower and k in (48,49,50) and g:
            A.c['paid_examined']+=1
            rr=lower(A,q,k,w,g)
            if rr is not None:
                changed[ix]=guard_rows(rr,c);delta=D.prob(g)
                gain+=delta;sites.append((ix,k,'whole',str(delta),len(rr)))
            elif split:
                # Existing measured/classical bits only. No information from x
                # or the verifier. Require exact equality on selected guard.
                support=set()
                for j in w:
                    for v in q[j].values():support.update(D.support(v))
                support.update(D.support(g))
                cand=list(dict.fromkeys(reversed(recent)))
                cand.sort(key=lambda j:bool(D.support(b[j])&support),reverse=True)
                best=None
                for j in cand[:split]:
                    if b[j]<2 or j==c:continue
                    for val in (0,1):
                        mask=D.and_(g,b[j] if val else D.neg(b[j]))
                        if not mask or mask==g:continue
                        delta=D.prob(mask)
                        if delta<Fraction(1,32) or (best is not None and delta<=best[0]):continue
                        A.c['branch_queries']+=1
                        rr=lower(A,q,k,w,mask)
                        if rr is not None:best=(delta,j,val,rr)
                if best is not None:
                    delta,j,val,rr=best
                    # Compute the complement into a private bit. The original
                    # lexical scope and original direct condition remain intact.
                    a0=rr if val else [row(k,w)]
                    a1=[row(k,w)] if val else rr
                    body=[row(65,bit=fresh),row(66,bit=fresh,cond=j)]
                    body+=guard_rows(a0,j if val else fresh)
                    body+=guard_rows(a1,fresh if val else j)
                    # a0 is the optimized branch iff val=1; for val=0 a1 is
                    # optimized and must execute on complement. Use explicit:
                    body=[row(65,bit=fresh),row(66,bit=fresh,cond=j)]
                    body+=guard_rows(rr,j if val else fresh)
                    body+=guard_rows([row(k,w)],fresh if val else j)
                    changed[ix]=guard_rows(body,c)
                    gain+=delta;sites.append((ix,k,'branch',str(delta),j,val,len(rr)))
        # Propagate exact original semantics, regardless of admitted edits.
        if g and k==17:q[w[0]]=A.compact(A.xor(q[w[0]],{0:g}))
        elif g and k==33:q[w[1]]=A.compact(A.xor(q[w[1]],A.masked(q[w[0]],g)))
        elif g and k==49:q[w[2]]=A.compact(A.xor(q[w[2]],A.mul(q[w[0]],q[w[1]],g)))
        elif g and k in (34,50):
            u,v=w[-2:];p=A.xor(q[u],q[v])
            p=A.masked(p,g) if k==34 else A.mul(q[w[0]],p,g)
            q[u]=A.compact(A.xor(q[u],p));q[v]=A.compact(A.xor(q[v],p))
        elif k==80:
            q[w[0]]=A.masked(q[w[0]],D.neg(g));b[m]=D.ite(g,D.node(ids[ix],0,1),b[m]);recent.append(m)
        elif k in (64,65,66):
            b[m]=D.ite(g,0 if k==64 else 1 if k==65 else D.neg(b[m]),b[m]);recent.append(m)
        elif k==18:raise ValueError('unexpected nonunitary reset in source')
        elif k not in (0,1,16,17,19,32,33,34,48,49,50):raise ValueError(op)
        after.append(sum(1<<j for j,f in enumerate(q) if not f))
    rr=[s for i,r in enumerate(rows) for s in changed.get(i,[r])]
    new=mod.write(h,regs,rr)
    hh,_,check=mod.read(new);assert check==rr
    DD,gg,_=mod.guards(rr,hh[3]);old=mod.expected(D,gs,rows);cost=mod.expected(DD,gg,rr)
    assert old-cost==gain,(old,cost,gain)
    report=dict(cap=cap,split=split,source=mod.sha(raw),candidate=mod.sha(new),
                exact_paid_before=str(old),exact_paid_after=str(cost),exact_saving=str(gain),
                sites=sites,counts=dict(A.c),pressure=dict(pressure),first_over35=first35,
                static_paid=sum(r[0]&127 in (48,49,50) for r in rr),
                instructions=len(rr),width=hh[2])
    return new,report,before,after

def advance_hmr(raw):
    h,regs,rows=mod.read(raw);depth=0;boundaries=[]
    for i,r in enumerate(rows):
        if depth==0:boundaries.append(i)
        if r[0]==129:depth+=1
        elif r[0]==1:depth-=1
        assert depth>=0
    assert depth==0
    boundaries.append(len(rows));lastq=[-1]*36;lastb=[-1]*h[3]
    move=collections.defaultdict(list);skip=set();depth=0;distance=[]
    for i,r in enumerate(rows):
        op,w,m,c,ang=r
        if op==80 and depth==0:
            cut=max(lastq[w[0]],lastb[m])+1
            j=boundaries[bisect.bisect_left(boundaries,cut)]
            if j<i:move[j].append(r);skip.add(i);distance.append(i-j)
        for j in w:lastq[j]=i
        if c is not None:lastb[c]=i
        if m is not None:lastb[m]=i
        if op==129:depth+=1
        elif op==1:depth-=1
    rr=[]
    for i,r in enumerate(rows):
        rr.extend(move.get(i,[]))
        if i not in skip:rr.append(r)
    assert len(rr)==len(rows)
    # Compare all HMR bit-version sequences, no coin remapping required.
    old=collections.defaultdict(list);new=collections.defaultdict(list)
    for rr0,dst in ((rows,old),(rr,new)):
        for r in rr0:
            if r[0]&127==80:dst[r[2]].append((r[0],r[1],r[3]))
    assert old==new
    return mod.write(h,regs,rr),dict(moved=len(skip),total_span=sum(distance),max_span=max(distance,default=0))

def pack35(raw,before,after):
    h,regs,rows=mod.read(raw);slots={i:i for i in range(22)};free=set(range(22,35));rr=[]
    for i,(op,w,m,c,a) in enumerate(rows):
        for j in w:
            if j not in slots:
                assert before[i]>>j&1
                if not free:return None,i
                s=min(free);free.remove(s);slots[j]=s
        rr.append((op,tuple(slots[j] for j in w),m,c,a))
        for j in list(slots):
            if after[i]>>j&1:free.add(slots.pop(j))
    for j in range(22):
        if j not in slots:return None,len(rows)
        a=slots[j]
        if a==j:continue
        b=next((k for k,v in slots.items() if v==j),None)
        rr.append(row(34,(a,j)));slots[j]=j
        if b is not None:slots[b]=a
        else:free.remove(j);free.add(a)
    hh=h[:];hh[2]=35
    d=mod.write(hh,regs,rr);assert mod.read(d)[0][2]==35
    return d,None

def paired(raw,new,limit=M):
    h,_,r=mod.read(raw);hh,_,s=mod.read(new);reports=[]
    for seed in (2026120261,2026120262):
        C=collections.Counter()
        for a in range(1,limit+1,131072):
            xs=np.arange(a,min(a+131072,limit+1),dtype=np.uint32)
            u=mod.cross.test.__globals__['run'](r,xs,seed+a,h[3]);v=mod.cross.test.__globals__['run'](s,xs,seed+a,hh[3])
            delta=0
            for (p,x),(qq,y) in zip(u[2],v[2],strict=True):
                assert p==qq;delta|=x^y
            C.update(shots=len(xs),parent_restore=u[0].bit_count(),child_restore=v[0].bit_count(),
                     phase=(u[1]^v[1]).bit_count(),rotation=delta.bit_count(),
                     parent_paid=u[3],child_paid=v[3])
        assert not any(C[k] for k in ('parent_restore','child_restore','phase','rotation')),C
        reports.append(dict(C,seed=seed));print('PAIRED',reports[-1],flush=True)
    return reports

def main():
    official,raw=load();Path('original.kmb').write_bytes(official);Path('parent.kmb').write_bytes(raw)
    moved,mr=advance_hmr(raw);print('EARLY_HMR',json.dumps(mr),flush=True)
    modes=[('cap24',raw,24,0),('cap64',raw,64,0),('cap128',raw,128,0),
           ('branch64',raw,64,6),('early_branch64',moved,64,6)]
    results=[];best=raw;bestkey=(Fraction(1435)*36,36,Fraction(1435));bestmode='parent'
    for name,src,cap,split in modes:
        new,rec,_,_=scan(src,cap,split)
        rec['mode']=name;rec['early_hmr']=mr if src==moved else None
        # Measure exact-zero live pressure after admitted replacements.
        _,pressure,pre,post=scan(new,cap,0,False)
        rec['post_pressure']=pressure['pressure'];rec['post_first_over35']=pressure['first_over35']
        packed,stop=pack35(new,pre,post);rec['pack35_stop']=stop
        if packed is not None:
            rec['packed35']=mod.sha(packed);new=packed
        hh,_,rr=mod.read(new);D,g,_=mod.guards(rr,hh[3]);cost=mod.expected(D,g,rr)
        key=(cost*hh[2],hh[2],cost);rec['final_width']=hh[2];rec['final_expected_paid']=str(cost)
        rec['final_sha']=mod.sha(new)
        Path(name+'.kmb').write_bytes(new)
        # Complete exact guard/phase comparison for every emitted candidate
        # that changes the scored objective, and for the HMR schedule control.
        if key<bestkey or name=='early_branch64':
            rec['paired']=paired(raw,new)
        if key<bestkey:best,bestkey,bestmode=new,key,name
        results.append(rec);print('MODE',json.dumps(rec),flush=True)
        Path('receipt.json').write_text(json.dumps(dict(parent=EXPECTED,early=mr,modes=results,best_mode=bestmode),indent=2))
    if bestmode=='parent':
        # Even if no scored gain, preserve the actually run HMR relocation control.
        best=Path('early_branch64.kmb').read_bytes();bestmode='early_branch64_control'
    Path('candidate.kmb').write_bytes(best)
    hh,_,rr=mod.read(best);D,g,_=mod.guards(rr,hh[3]);cost=mod.expected(D,g,rr)
    result=dict(parent=EXPECTED,source_public=mod.sha(official),early=mr,modes=results,
                best_mode=bestmode,candidate=mod.sha(best),width=hh[2],
                exact_expected_paid=str(cost),positive=(hh[2],cost)<(36,Fraction(1435)),official=False)
    Path('receipt.json').write_text(json.dumps(result,indent=2));print('FINAL',json.dumps({k:v for k,v in result.items() if k!='modes'}),flush=True)

if __name__=='__main__':main()
