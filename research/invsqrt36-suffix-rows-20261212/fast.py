from pathlib import Path
import numpy as np,sys,hashlib,time
from collections import Counter
from functools import reduce
from operator import xor,and_
N=3133452
raw=__import__('kickmix').Circuit.from_file('path36.kmb').__str__().splitlines()
def op(r):
 gate,*args=r.split()
 cond=int(args[-1][1:]) if 'if' in args else None
 if cond!=None:args=args[:-2]
 qs=[int(a[1:]) for a in args if a.startswith('q')]
 bs=[int(a[1:]) for a in args if a.startswith('b')]
 return gate,qs,bs[0] if bs else None,cond
ops=[None]+list(map(op,raw))
def col(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
def xorlist(w,L):return reduce(xor,[w[j] for j in L],0)
def replay(n=65536,seed=71,allzero=False,force=False):
 rng=np.random.default_rng(seed)
 xs=np.arange(1,N+1,dtype=np.uint32) if n==N else rng.integers(1,N+1,size=n,dtype=np.uint32)
 if n!=N:xs[:n//2]=np.arange(1,n//2+1); xs[n//2:]=rng.integers(n//2+1,N+1,size=n//2,dtype=np.uint32)
 full=(1<<n)-1
 q=[col((xs>>k)&1) for k in range(22)]+[0]*14+[full]
 b=[0]*3000
 stack=[full]
 for i,(g,w,j,cond) in enumerate(ops[1:],1):
    t=stack[-1] if cond==None else stack[-1]&b[cond]
    yield i,g,w,j,cond,q,t,b,stack
    if g=='PUSH_CONDITION':stack.append(t)
    elif g=='POP_CONDITION':stack.pop()
    elif g=='BIT_INVERT':b[j]^=t
    elif g=='HMR':
        q[w[0]]&=~t
        a=0 if allzero else (full if force else int.from_bytes(rng.bytes((n+7)//8),'little'))
        b[j]^=(a^b[j])&t
    elif g.endswith('SWAP'):
        r,s=w[-2:]
        y=(q[r]^q[s])&t
        if len(w)==3:y&=q[w[0]]
        q[r]^=y;q[s]^=y
    elif g.endswith('X'):
        q[w[-1]]^=reduce(and_,[q[k] for k in w[:-1]],t)
def solve(B,v):
    y=0
    while v:
        if not (u:=B.get(v.bit_length())):return None
        v^=u[0];y^=u[1]
    return y
def add(B,v,y):
    while v:
        if not (u:=B.get(v.bit_length())):
            B[v.bit_length()]=v,y
            return
        v^=u[0];y^=u[1]
    return y
def vec(k):return [j for j in range(k.bit_length()) if k>>j&1]
