"""Reconstruct the 37th gate of the terminal group from the 36-gate solution."""
from hmr import *
from greedy import greedy
here=Path(__file__).resolve().parent
D=json.loads((here/'run0.1/schedule.json').read_text())
F,V,G=setup(D)
F=F[:9]+F[14:17]+F[9:14]+[F[17]]
t=D['ord_full'][:31]
O=D['ord_full'][31:]
U=[lift(D,x) for x in D['U81_199']]+[lift(D,D[k+'_199']) for k in ['p1','p2','p3']]
A=F+V+U+[z for i in t for z in G[i]]
P=apply(V,7)
assert D['protect']==[P]
import random
rr=random.Random(5)
fits=[]
for g in O[13:27]:
    W=O[:13]+[k for k in O[13:27] if k!=g]+[g]+O[27:]
    Z=F+[V[0]]+[v for i in W[-37:] for v in G[i]]+[P]
    assert len(Z)==94
    try:marks=greedy(Z,19,18)[2]
    except ValueError:continue
    for _ in range(30):
        B=A[:];peaks=[]
        for j,h in enumerate(W[:26]):
            need=F+[P]+[v for i in W[j:] for v in G[i]]
            B.extend(G[h])
            assert rank(B+need)==145
            peaks.append(rank(B)+rank(need)-145)
        if max(peaks)<=98 and rank(B)==145:
            print('gate',g,'marks',marks,'peak before removing tags',max(peaks))
            fits.append((len(marks),g,t+W))
            break
        W[13:26]=rr.sample(W[13:26],13)
best,g,D['ord_full']=min(fits)
assert best==2 and g==44
assert D==json.loads((here/'pad44.json').read_text())
cert=json.loads((here/'angle_k_0.json').read_text())
assert all(cert[k]==v for k,v in D.items())
Z=F+[V[0]]+[v for i in D['ord_full'][-37:] for v in G[i]]+[P]
plain=F+Z[19:]
# Iterated closure under products whose linear combination returns to the live subspace.
space=bs(plain)
seed=F[:]
while True:
    n=len(seed)
    B=space.copy();fresh=bs(seed)
    for a in range(n):
        for b in range(a):
            rem,m=add(B,seed[a]&seed[b],0)
            if not rem:
                z=apply(plain,m)
                if add(fresh,z)[0]:seed.append(z)
    if len(seed)==n:break
assert len(seed)==21 and rank(plain)==93
print('quadratic closure without an extra control',len(seed),'of',rank(plain))
for mask in (1,2,3):
    R,recipes,marks=greedy(Z,19,18,first_mask=mask)
    print('initial combination',mask,'marks',marks)
    assert len(marks)==(1 if mask==3 else 2)
    for j,use in enumerate(recipes,19):
        assert all(a<j and b<j for a,b in use)
        assert apply(Z,R[j])==XX(apply(Z,R[a])&apply(Z,R[b])for a,b in use)
