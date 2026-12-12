import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','early36'))
from cubic import *
import numpy as np, math
from math import isqrt
xs=sim.sample(3000); NS=len(xs); ONES=(1<<NS)-1
times=[100,300,500,700,1000,1500,2000,3000,4000,5000,6000,7000,7118,7400,7800,8300,8366,9300,10850,13800,16000,18100,20000]
S,E=simulate(xs,None,lo=min(times),hi=max(times),keep=True)
X=[int(v) for v in xs]
cands={}
for K in range(16,48):
    cands['rs%d'%K]=[isqrt((1<<(2*K))//x) for x in X]       # ~2^K/sqrt(x)
for K in range(0,26):
    cands['sq%d'%K]=[isqrt(x<<(2*K)) for x in X]            # sqrt(x)*2^K
for K in range(16,48):
    cands['inv%d'%K]=[(1<<K)//x for x in X]
nl=[x.bit_length() for x in X]
cands['nlz']=nl
sh=[(22-x.bit_length())//2 for x in X]
M=[x<<(2*k) for x,k in zip(X,sh)]
cands['shift']=sh; cands['mant']=M
for K in range(10,48):
    cands['rsm%d'%K]=[isqrt((1<<(2*K))//m) for m in M]
    cands['rsm%dr'%K]=[((1<<(2*K))//m) - isqrt((1<<(2*K))//m)**2 for m in M]
for K in range(0,26):
    cands['sqm%d'%K]=[isqrt(m<<(2*K)) for m in M]
sh1=[(22-x.bit_length()) for x in X]
M1=[x<<k for x,k in zip(X,sh1)]
cands['shift1']=sh1; cands['mant1']=M1
for K in range(10,48):
    cands['rsm1_%d'%K]=[isqrt((1<<(2*K))//m) for m in M1]
bitv={}
for name,vals in cands.items():
    mx=max(vals).bit_length()
    for b in range(mx):
        v=sum(((vals[i]>>b)&1)<<i for i in range(NS))
        bitv[v]=(name,b); bitv[v^ONES]=(name,b,'~')
for t in times:
    s=S[t]; hits=[]
    for i in range(36):
        if s[i] in (0,ONES): continue
        if s[i] in bitv: hits.append((i,bitv[s[i]]))
    print(t,hits,flush=True)
