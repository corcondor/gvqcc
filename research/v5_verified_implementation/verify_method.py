#!/usr/bin/env python3
"""Exhaustive 12-bit Gray codec, dirty scatter, and exact terminal gate replay."""
from itertools import product
def enc(x):
    b=[(x>>i)&1 for i in range(12)]
    for k in range(11): b[k]^=b[k+1]
    return tuple(b)
def dec(x):
    b=list(x)
    for k in range(10,-1,-1): b[k]^=b[k+1]
    return sum(v<<i for i,v in enumerate(b))
words=[enc(x) for x in range(4096)]
assert len(set(words))==4096
assert all(dec(w)==x for x,w in enumerate(words))
assert words[0]==(0,)*12 and all(any(w) for w in words[1:])
for x,y,p in product(range(2),repeat=3):
    assert (y^x)^(x^p)==y^p
    assert (x^p)^p==x
pre=[(1,2,6),(1,),(2,),(3,4,1),(1,5,2)]
n=0
for bits in product(range(2),repeat=7):
    q=list(bits)
    def apply(g):
        if len(g)==1:q[g[0]]^=1
        else:a,b,t=g;q[t]^=q[a]&q[b]
    for g in pre:apply(g)
    phase=q[0]&q[6]&q[2]
    for g in reversed(pre):apply(g)
    assert tuple(q)==bits
    if not (bits[0]&bits[6]):
        assert phase==int(all(bits[:6]))
        n+=1
assert n==96
print("PASS: 4096 Gray words; 128 restoration and 96 conditional phase assignments")
