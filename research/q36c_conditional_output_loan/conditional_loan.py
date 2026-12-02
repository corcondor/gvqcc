"""Conditional-clean destructive zero-phase and output measurement.
Uses the archived #610 Gen interface (direct_tail.py). Full compiler and
symbolic ANF/BDD certificates are distributed in the companion archive.
"""
from direct_tail import Gen
from fractions import Fraction as F
from functools import lru_cache

@lru_cache(None)
def flag_cost(k,s):
    if k==1:return F(0)
    if s<2 and k>2:return F(10**6)
    p=max(0,k-1-s)
    if p>0 and s<2:return F(10**6)
    z=F(k-1)
    for j in range(3,p+3):
        z+=Gen.pcost(j,s-1)[0]/2
    return z

@lru_cache(None)
def layout(n,s):
    opts=[]
    for a in range(2,n-2):
        for b in range(2,n-a-1):
            r=n-a-b
            dirty=max(0,r-1-(s-2))
            if r<2 or dirty>a+b or s<3:continue
            c=flag_cost(a,s)+flag_cost(b,s-1)+r+F(dirty,2)+(Gen.pcost(a,s)[0]+Gen.pcost(b,s)[0])/2
            opts.append((c,a,b,dirty))
    return min(opts,default=(F(10**6),0,0,0))

class LoanGen(Gen):
    def hmr_as(self,w,b):
        self.add(80,w,bit=b)
    def flag_root(self,w,free):
        assert len(w)>=2
        free=sorted(free);live={1:w[0]}
        p=max(0,len(w)-1-len(free))
        def retire(j):
            t=live.pop(j);coin=self.hmr(t);free.append(t);free.sort()
            if j-1 in live:
                self.add(32,live[j-1],w[j-1],g=coin)
            else:
                self.add(1,g=coin);self.phase_pos(w[:j],free.copy());self.add(1)
        for j in range(2,len(w)+1):
            assert free and j-1 in live
            t=free.pop(0);self.add(49,live[j-1],w[j-1],t);live[j]=t
            if j>=3 and j-1<=p+1:retire(j-1)
        root=live[len(w)]
        for j in sorted([k for k in live if k not in (1,len(w))],reverse=True):retire(j)
        assert len(live)==2
        return root
    def phase_zero_measure(self,w,free):
        n,s=len(w),len(free);cost,a,b,d=layout(n,s)
        assert cost<10**6,(n,s)
        if cost>=Gen.pcost(n,s)[0]:
            self.phase_zero(w,free)
            return [self.hmr(q) for q in w]
        groups=[w[:a],w[a:a+b]];prefix=w[:a+b];rest=w[a+b:]
        assert len(rest)>=2
        for q in w:self.add(17,q)
        r0=self.flag_root(groups[0],free)
        r1=self.flag_root(groups[1],[q for q in free if q!=r0])
        roots=[r0,r1]
        for q in prefix:self.add(17,q)
        work=[q for q in free if q not in roots]+prefix[:d]
        assert len(work)>=len(rest)-1
        nodes=[];p=rest[0]
        for q,t in zip(rest[1:],work):
            self.add(49,p,q,t);nodes.append((p,q,t));p=t
        self.add(48,r0,r1,p)
        gc=[self.hmr(q) for q in roots];comp=[]
        for m in gc:
            bit=self.fresh();self.add(65,bit=bit);self.add(66,bit=bit,g=m);comp.append(bit)
        wb={q:self.fresh() for q in w}
        borrowed=set(prefix[:d]);owner={q:i for i,G in enumerate(groups) for q in G}
        for u,v,t in reversed(nodes):
            if t not in borrowed:
                self.add(32,u,v,g=self.hmr(t));continue
            i=owner[t]
            self.add(49,u,v,t,g=gc[i])
            self.add(1,g=comp[i]);self.hmr_as(t,wb[t]);self.add(32,u,v,g=wb[t]);self.add(1)
        for i,G in enumerate(groups):
            self.add(1,g=gc[i])
            for q in G:self.add(17,q)
            self.phase_pos(G,free.copy())
            for q in reversed(G):self.add(17,q)
            for q in G:
                if q in borrowed:self.hmr_as(q,wb[q])
            self.add(1)
            for q in G:
                if q not in borrowed:self.hmr_as(q,wb[q])
        for q in rest:self.add(17,q);self.hmr_as(q,wb[q])
        return [wb[q] for q in w]
