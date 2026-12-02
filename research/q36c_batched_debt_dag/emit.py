# SPDX-License-Identifier: Apache-2.0
# Exact q36c full KMB: multi-measurement prefix debt sharing.
import sys,struct,json,functools
from pathlib import Path
from fractions import Fraction
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_temporal_field_projection'))
from build import Tape,sha,PARENT,verify_phase
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_tree_phase_pebble'))
from patch import SITES
U=1<<40
INF=(1<<60,1<<60,0,0)
BASE=691866
def unit(p,h):return (p*U,h*U,p,h)
def add(a,b):
    if a[0]==INF[0] or b[0]==INF[0]:return INF
    return tuple(x+y for x,y in zip(a,b))
def scale(a,e):
    if a[0]==INF[0]:return INF
    assert a[0]%(1<<e)==a[1]%(1<<e)==0
    return (a[0]>>e,a[1]>>e,*a[2:])
def parse(path):
    p={}
    for n in range(1,4):
        for s in range(7):p[n,s]=(unit(int(n==3),0),[])
    for l in open(path):
        n,s,c,h,sp,sh,m,*a=map(int,l.split());assert len(a)==m
        p[n,s]=((c,h,sp,sh),a)
    return p
class Emitter:
    def __init__(self,p):
        self.p=p;self.rows=[];self.bit=BASE;self.cache={}
    def emit(self,k,a=0,b=0,t=0,bit=0,g=None):
        self.rows.append((k|(128 if g is not None else 0),a,b,t,bit,0 if g is None else g))
    def fresh(self):
        z=self.bit;self.bit+=1;assert self.bit<((1<<30)//1536);return z
    def push(self,c):self.emit(1,g=c)
    def pop(self):self.emit(1)
    def measure(self,q):
        b=self.fresh();self.emit(80,q,bit=b);return b
    def complement(self,b):
        c=self.fresh();self.emit(65,bit=c);self.emit(66,bit=c,g=b);return c
    def small_phase(self,w,g=None):
        assert 1<=len(w)<=3
        self.emit({1:16,2:32,3:48}[len(w)],*w,g=g)
    def parts(self,d,s):
        key=tuple(d),s
        if key in self.cache:return self.cache[key]
        v=[(unit(0,0),[])]
        for j in range(1,len(d)+1):
            a,b=v[j-1];c=add(a,scale(self.p.get((d[j-1],s),(INF,[]))[0],1))
            best=(c,b+[(j-1,j,False)])
            if d[j-1]<=s+3:
                for i in range(j):
                    c=unit(0,0)
                    for z in range(i,j):
                        c=add(c,scale(unit(max(0,d[z]-2),max(0,d[z]-3)),j-z))
                    c=add(v[i][0],c)
                    if c<best[0]:best=(c,v[i][1]+[(i,j,True)])
            v.append(best)
        self.cache[key]=v[-1];return v[-1]
    def direct(self,w,free,ds,coins):
        assert len(ds)==len(coins) and ds==sorted(set(ds))
        comps=[self.complement(b) for b in coins]
        for i,n in enumerate(ds):
            # Exclusive maximum-active coefficient: no verifier input
            # information, just the independent outcomes of retired HMRs.
            self.push(coins[i])
            for b in comps[i+1:]:self.push(b)
            guards=dict(zip(ds[:i],coins[:i]))
            if n<=3:
                for k,b in guards.items():self.small_phase(w[:k],b)
                self.small_phase(w[:n])
            else:
                live={1:w[0]};tmp=sorted(free)
                for k in range(2,n-1):
                    t=tmp.pop(0);self.emit(49,live[k-1],w[k-1],t);live[k]=t
                    if k in guards:self.emit(16,t,g=guards[k])
                if n-1 in guards:self.emit(32,live[n-2],w[n-2],g=guards[n-1])
                self.emit(48,live[n-2],w[n-2],w[n-1])
                for k in range(n-2,1,-1):
                    c=self.measure(live[k]);self.emit(32,live[k-1],w[k-1],g=c)
            for _ in comps[i+1:]:self.pop()
            self.pop()
    def gen(self,w,free):
        n,s=len(w),len(free)
        assert len(set(w+free))==n+s
        if n<=3:self.small_phase(w);return
        cost,act=self.p[n,s];assert cost!=INF
        live={1:w[0]};free=sorted(free);ph=0
        for a in act:
            if a>0:
                j=a;assert j not in live and j-1 in live and free
                t=free.pop(0);self.emit(49,live[j-1],w[j-1],t);live[j]=t
            elif a==0:
                ph+=1
                if n-1 in live:self.emit(32,live[n-1],w[-1])
                else:self.emit(48,live[n-2],w[-2],w[-1])
            else:
                r=-a;js=[j for j in range(2,n) if r>>(j-2)&1]
                coins={}
                for j in js:
                    t=live.pop(j);coins[j]=self.measure(t);free.append(t)
                free.sort();groups={}
                for j in js:
                    base=max(i for i in live if i<j)
                    groups.setdefault(base,[]).append(j)
                for base,jj in groups.items():
                    ds=[j-base+1 for j in jj]
                    cc=[coins[j] for j in jj]
                    terms=[live[base]]+w[base:jj[-1]]
                    dcost,parts=self.parts(ds,len(free))
                    assert dcost!=INF
                    for l,r0,direct in parts:
                        if direct:self.direct(terms,free.copy(),ds[l:r0],cc[l:r0])
                        else:
                            assert r0-l==1
                            self.push(cc[l]);self.gen(terms[:ds[l]],free.copy());self.pop()
        assert ph==1 and list(live)==[1] and len(free)==s
    def main(self,W,C):
        for w in W:self.emit(17,w)
        self.gen(W,list(C))
        for w in reversed(W):self.emit(17,w)
        return self.rows
class BDD:
    def __init__(self):
        self.nodes=[None,None];self.unique={};self.n=0
    def mk(self,v,l,h):
        if l==h:return l
        key=v,l,h
        if key not in self.unique:self.unique[key]=len(self.nodes);self.nodes.append(key)
        return self.unique[key]
    def var(self):self.n+=1;return self.mk(self.n,0,1)
    @functools.lru_cache(None)
    def app(self,op,a,b):
        if a>b:return self.app(op,b,a)
        if op==0:
            if not a:return 0
            if a==1:return b
            if a==b:return a
        else:
            if not a:return b
            if a==b:return 0
        if a<2 and b<2:return (a&b) if op==0 else (a^b)
        v=min(self.nodes[x][0] if x>=2 else 1<<30 for x in (a,b))
        def split(x):
            return self.nodes[x][1:] if x>=2 and self.nodes[x][0]==v else (x,x)
        l,h=split(a);m,n=split(b)
        return self.mk(v,self.app(op,l,m),self.app(op,h,n))
    def mul(self,a,b):return self.app(0,a,b)
    def xor(self,a,b):return self.app(1,a,b)
    @functools.lru_cache(None)
    def prob(self,a):
        if a<2:return Fraction(a)
        v,l,h=self.nodes[a];return (self.prob(l)+self.prob(h))/2
def certify(rr,W,C):
    # Independent signed quantum monomials and reduced ordered BDDs for
    # arbitrary measurement histories. No sampled equality or degree shortcut.
    B=BDD();q={w:frozenset({w+1}) for w in W};q.update({w:None for w in C})
    init=q.copy();b={};scope=[];g=1;phase={};paid=Fraction(0);hmr=Fraction(0);sp=sh=0
    def product(*x):
        if any(a is None for a in x):return None
        r=frozenset.union(frozenset(),*x)
        return None if any(-a in r for a in r) else r
    def addphase(x,c):
        if x is None or not c:return
        v=B.xor(phase.get(x,0),c)
        if v:phase[x]=v
        else:phase.pop(x,None)
    for op,a,c,t,bit,cond in rr:
        k=op&127;direct=b[cond] if op&128 else 1
        if k==1:
            if op&128:scope.append((g,q.copy()));g=B.mul(g,direct)
            else:g,old=scope.pop();assert old==q
            continue
        e=B.mul(g,direct)
        if k in (48,49):paid+=B.prob(e);sp+=1
        if k==80:hmr+=B.prob(e);sh+=1
        if k==17:assert direct==1 and q[a] is not None and len(q[a])==1;q[a]=frozenset({-next(iter(q[a]))})
        elif k==49:assert direct==1 and q[t] is None;q[t]=product(q[a],q[c])
        elif k in (16,32,48):addphase(product(*[q[w] for w in [a,c,t][:{16:1,32:2,48:3}[k]]]),e)
        elif k==80:
            assert direct==1 and a in C and bit not in b
            b[bit]=B.var();addphase(q[a],B.mul(g,b[bit]));q[a]=None
        elif k==65:assert direct==1 and bit not in b;b[bit]=1
        elif k==66:assert bit in b;b[bit]=B.xor(b[bit],direct)
        else:raise ValueError(k)
    assert not scope and q==init and phase=={frozenset(-w-1 for w in W):1}
    ans=(int(paid*U),int(hmr*U),sp,sh)
    assert ans[0]==paid*U and ans[1]==hmr*U
    return ans,len(B.nodes)
def main():
    src,dst,plans,audit,mapfile=sys.argv[1:]
    assert sha(src)==PARENT
    t=Tape(src);p=parse(plans);patches=[];newbits=BASE
    approved={int(x.split()[1]) for x in open(audit) if x.startswith('SAFE ')}
    for lo,hi,W,C,oldcost in SITES:
        old=t.read(lo,hi)
        assert verify_phase(old,W,C)==(oldcost,31)
        if lo not in approved:continue
        e=Emitter(p);e.bit=newbits
        rr=e.main(W,C);cert,nodes=certify(rr,W,C)
        assert cert==p[len(W),len(C)][0],(cert,p[len(W),len(C)][0])
        newcost=Fraction(cert[0],U);newhmr=Fraction(cert[1],U)
        print('BATCH_CERT',lo,'local_paid',str(oldcost),'->',str(newcost),'expected_HMR',str(newhmr),'static_HMR',cert[3],'BDD_nodes',nodes,'ops',len(rr),flush=True)
        if newcost>=oldcost:continue
        newbits=e.bit;patches.append((lo,hi,rr))
    if not patches:
        print('NO_BATCH_GAIN',flush=True);return
    t.write(dst,patches)
    with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',newbits))
    old=np.flatnonzero((t.ops&127)==80).astype('<u8');keys=[];cur=0;fresh=1<<60
    for lo,hi,rr in patches:
        x,y=np.searchsorted(old,[lo,hi]);keys.extend(old[cur:x].tolist())
        assert y-x==31
        for r in rr:
            if (r[0]&127)==80:keys.append(fresh);fresh+=1
        cur=y
    keys.extend(old[cur:].tolist());np.asarray(keys,dtype='<u8').tofile(mapfile)
    print('BATCH_FULL_KMB',sha(dst),'width',900,'patched',len(patches),'HMR',len(old),'->',len(keys),'classical_bits',newbits,'ops',len(t.ops)+sum(len(rr)-(hi-lo) for lo,hi,rr in patches),flush=True)
if __name__=='__main__':main()
