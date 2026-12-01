"""Independent field and transpose certificate for public dual-code mask gauge.
This does not simulate the DQI decoder or compute official scores."""
import json,random,functools
P=[1867,1492,469,951,3563,2949,1881,2549,1689,767,1963,3839,765,3060,1979,1247,984,1415,1528,3056,1971,1771,3071,1965,3815,2921,1665,935,907,2931,1758,3536,3059,1973,763,3052,1931,1016,2032,4064,3987,3957,3769,2008,1503,3311,841,455,968,711,3520,3027,2037,4074,3975,3933,3817,1777,2967,1917,3834,3495,2551,957,976,3795,3573,2557,3811,1697]
DUAL=[2089,1044,522,261,130,65,32,16,8,4,2,1]
def slow(a,b):
    z=0
    while b:
        if b&1:z^=a
        a<<=1
        if a&4096:a^=0x1053
        b>>=1
    return z
E=[1]
for _ in range(4094):E.append(slow(E[-1],2))
assert len(set(E))==4095 and slow(E[-1],2)==1
LOG={x:i for i,x in enumerate(E)}
def m(a,b):return E[(LOG[a]+LOG[b])%4095] if a and b else 0
def inv(a):return E[-LOG[a]%4095]
def xor(xs):return functools.reduce(int.__xor__,xs,0)
def trace(a):
    z=0
    for _ in range(12):z^=a;a=m(a,a)
    assert z in (0,1);return z
TR=[trace(i) for i in range(4096)]
assert all(TR[m(d,1<<j)]==int(i==j)for i,d in enumerate(DUAL)for j in range(12))
def ev(p,x):
    z=0
    for a in reversed(p):z=m(z,x)^a
    return z
L=[]
for x in P:
    p=[1];den=x
    for y in P:
        if y==x:continue
        q=[0]*(len(p)+1)
        for j,v in enumerate(p):q[j]^=m(y,v);q[j+1]^=v
        p=q;den=m(den,x^y)
    p=[m(v,inv(den))for v in p]
    assert len(p)==70 and all(m(y,ev(p,y))==int(x==y)for y in P)
    L.append(p)
def mask_to_field(v):return xor(d for j,d in enumerate(DUAL) if v>>j&1)
def coeff(mask):
    u=[0]*70
    for x,p in zip(P,L):
        a=mask_to_field(mask[x])
        for j,c in enumerate(p):u[j]^=m(a,c)
    return u
rng=random.Random(20261201);checks=0
# All weights 0..35. Completely arbitrary legal finite-field values.
for w in range(36):
    for _ in range(8):
        xs=rng.sample(E,w);es=[rng.randrange(1,4096)for x in xs]
        mask={x:rng.randrange(4096)for x in set(xs+P)}
        u=coeff(mask)
        assert all(m(x,ev(u,x))==mask_to_field(mask[x])for x in P)
        S=[0]*70
        for x,e in zip(xs,es):
            t=m(x,e)
            for j in range(70):S[j]^=t;t=m(t,x)
        old=xor((mask[x]&e).bit_count()&1 for x,e in zip(xs,es))
        res=xor(TR[m(mask_to_field(mask[x])^m(x,ev(u,x)),e)]for x,e in zip(xs,es))
        assert old==res^xor(TR[m(a,b)]for a,b in zip(u,S))
        checks+=1
print(json.dumps(dict(interpolation_entries=4900,trace_dual_entries=144,all_weight_reference_checks=checks,official=False)))
