import random,json
def mul(a,b):
    c=0
    while b:
        if b&1:c^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return c
A=[0]*816
for h in range(24):
    u=(1<<h) if h<12 else 0
    v=(1<<(h-12)) if h>=12 else 0
    for j in range(68):
        u,v=v,mul(1301,v)^mul(2602,u)
        for k in range(12):
            if (v>>k)&1:A[12*j+k]|=1<<h
def synth(groups):
    allops=[]
    for G in groups:
        buckets={}
        for j,a in enumerate(A):
            m=sum(((a>>h)&1)<<k for k,h in enumerate(G))
            if m:buckets.setdefault(m,[]).append(j+24)
        for p,a in enumerate(G):
            prev=0
            for i in range(1<<p):
                g=i^(i>>1); dest=buckets.get((1<<p)|g,[])
                if not dest:continue
                z=g^prev;prev=g
                allops.extend((G[q],a) for q in range(p) if z>>q&1)
                allops.extend((a,t) for t in dest)
            allops.extend((G[q],a) for q in range(p) if prev>>q&1)
    return allops
def verify(gates):
    v=[1<<i for i in range(840)]
    for a,b in gates:v[b]^=v[a]
    assert v==[1<<i for i in range(24)]+[(1<<(24+k))^x for k,x in enumerate(A)]
    for a,b in reversed(gates):v[b]^=v[a]
    assert v==[1<<i for i in range(840)]
groups=[list(range(a,a+8)) for a in (0,8,16)]
best=synth(groups);verify(best)
# Seeded deterministic ordering search; tests equivalence independent of input instances.
r=random.Random(361);p=sum(groups,[])
for i in range(250):
    c=p[:]
    q,s=r.sample(range(24),2);c[q],c[s]=c[s],c[q]
    g=synth([c[k:k+8] for k in (0,8,16)])
    if len(g)<len(best):best=g;p=c
verify(best)
open('chart_gates.inc','w').write(',\n'.join('{%d,%d}'%tuple(g) for g in best)+'\n')
print(json.dumps(dict(original=sum(x.bit_count() for x in A),optimized=len(best),groups=p),indent=2))
