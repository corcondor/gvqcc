"""Stochastic carry DP allowing reversible in-place carries on the incoming carry
and on clean carry chains. State includes hidden carry and frozen data frames.
Research model only: no full KMB emitter for these extra actions.
"""
from fractions import Fraction
from functools import lru_cache
import math

def solve(n=7,s=3,H=20,depth=2):
    def norm(C,S,R):
        tops={C[-1]}|{a[-1] for a in S};frozen={i for a in (C,)+S for i in a[1:]}
        for i in range(n):
            if i in tops or (i-1 in tops and i not in frozen):R&=~(1<<i)
        return R
    def state(p,C,S,R):
        S=tuple(sorted(S));return p,C,S,norm(C,S,R)
    root=state(0,(-1,),(),0);goal=state(n+1,(-1,),(),0)
    def edges(u):
        p,C,S,R=u;tops={C[-1]}|{a[-1] for a in S};occupied=set(C)|{i for a in S for i in a};out=[]
        for a in S:
            if len(a)==1:
                i=a[0];T=tuple(v for v in S if v!=a);out.append((('m',i),0,state(p,C,T,R),state(p,C,T,R^(1<<i))))
        for i in range(min(n,p+1)):
            if i in occupied or i-1 not in tops:continue
            if len(S)<s:out.append((('c',i),1,state(max(p,i+1),C,S+((i,),),R),None))
            if i-1==C[-1] and len(C)-1<depth:out.append((('push',i),1,state(max(p,i+1),C+(i,),S,R),None))
            for a in S:
                if i-1==a[-1] and len(a)-1<depth:out.append((('push',i),1,state(max(p,i+1),C,tuple(v for v in S if v!=a)+(a+(i,),),R),None))
        if len(C)>1:out.append((('pop',C[-1]),1,state(p,C[:-1],S,R),None))
        for a in S:
            if len(a)>1:out.append((('pop',a[-1]),1,state(p,C,tuple(v for v in S if v!=a)+(a[:-1],),R),None))
        if p==n and n-1 in tops:out.append((('term',n),1,state(n+1,C,S,R),None))
        return out
    states=[root];ids={root:0};trans=[]
    for u in states:
        es=[]
        for a,c,v,w in edges(u):
            for z in (v,w):
                if z is not None and z not in ids:ids[z]=len(states);states.append(z)
            es.append((a,c,ids[v],ids[w] if w is not None else None))
        trans.append(es)
    order=sorted(range(len(states)),key=lambda z:len(states[z][2]))
    prev=[math.inf]*len(states);pols=[]
    for h in range(H+1):
        val=[math.inf]*len(states);pol=[None]*len(states)
        for z in order:
            if states[z]==goal:val[z]=0.;pol[z]=(('done',),0,None,None);continue
            for a,c,v,w in trans[z]:
                if c==0:x=(val[v]+val[w])/2
                elif h:x=1+prev[v]
                else:continue
                if x<val[z]:val[z]=x;pol[z]=(a,c,v,w)
        pols.append(pol);prev=val
    @lru_cache(None)
    def exact(h,z):
        a,c,v,w=pols[h][z];return Fraction(0) if a[0]=='done' else (exact(h,v)+exact(h,w))/2 if c==0 else 1+exact(h-1,v)
    return states,pols,0,exact(H,0),norm
if __name__=='__main__':
 import sys
 n,s,H,d=map(int,sys.argv[1:]);p=solve(n,s,H,d);print(n,s,H,d,len(p[0]),p[3])
