import os
import sys, os, json, random; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import sim, numpy as np
OPS=sim.OPS; H=23; rows=sim.rows
def simulate(xs, coin_seed=None, force0=(), lo=0, hi=10**9, keep=False):
    NS=len(xs); ONES=(1<<NS)-1; rnd=random.Random(coin_seed)
    q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
    bits={}; stack=[ONES]; states={}; erased={}
    for n,(op,idx,cond,bit) in enumerate(OPS):
        if n<H: continue
        if keep and lo<=n<=hi: states[n]=tuple(q)
        if n>hi: break
        m=stack[-1]
        if cond is not None: m&=bits.get(cond,0)
        if op=="PUSH_CONDITION": stack.append(m); continue
        if op=="POP_CONDITION": stack.pop(); continue
        if op=="BIT_INVERT": bits[bit]=bits.get(bit,0)^m; continue
        if op in("Z","CZ","CCZ","NEG","Z_POW"): continue
        if not m: continue
        if op=="HMR":
            k=idx[0]; erased[(n,bit)]=(q[k],m)
            r=0 if (coin_seed is None or bit in force0) else rnd.getrandbits(NS)
            bits[bit]=(bits.get(bit,0)&~m)|(r&m); q[k]&=~m
        elif op=="CX": q[idx[1]]^=q[idx[0]]&m
        elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]&m
        elif op=="X": q[idx[0]]^=m
        elif op=="SWAP": a,b=idx; d=(q[a]^q[b])&m; q[a]^=d; q[b]^=d
        elif op=="CSWAP": c,a,b=idx; d=(q[a]^q[b])&q[c]&m; q[a]^=d; q[b]^=d
    return states, erased
def insert(basis,v):
    while v:
        p=v&-v
        if p in basis: v^=basis[p]
        else: basis[p]=v; return True
    return False
def reduce(basis,v):
    while v:
        p=v&-v
        if p in basis: v^=basis[p]
        else: return v
    return 0
