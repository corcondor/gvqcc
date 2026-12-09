#!/usr/bin/env python3
"""Lucas/Mobius exact phase degree certificate for DQI. Diagnostic, not decoder."""
import hashlib,itertools,json,math,random,sys
N=4095
def mul(a,b):
    c=0
    while b:
        if b&1:c^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return c
E=[1]
for _ in range(1,N):E.append(mul(E[-1],2))
assert len(set(E))==N and mul(E[-1],2)==1
L={x:i for i,x in enumerate(E)}
def m(a,b):return E[(L[a]+L[b])%N] if a and b else 0
def inv(a):return E[-L[a]%N]
def sx(a):
    v=0
    for x in a:v^=x
    return v
def syndrome(points,amps,inds):
    return [sx(m(amps[j],E[(L[points[j]]*k)%N]) for j in inds) for k in range(1,71)]
def test():
    rng=random.Random(873095711)
    checks=0; null_checks=0; mask_odd=0
    for trial in range(24):
        points=[E[j] for j in rng.sample(range(N),71)]
        amps=[inv(m(x,math_prod(x^y for y in points if y!=x))) for x in points]
        assert syndrome(points,amps,range(71))==[0]*70
        null_checks+=70
        mask=[rng.randrange(4096) for _ in points]
        phases=[(a&b).bit_count()%2 for a,b in zip(amps,mask)]
        if sx(phases)!=1:continue
        mask_odd+=1
        for k in range(71):
            chosen=set(rng.sample(range(70),k))
            representative=chosen if k<=35 else set(range(71))-chosen
            assert len(representative)<=35
            assert syndrome(points,amps,chosen)==syndrome(points,amps,representative)
            assert sx(phases[j] for j in representative)==(sx(phases[j] for j in¶»§q«^