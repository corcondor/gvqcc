"""Independent audit of exact continuant-loop word schedule.
Local certificate only, not native full-KMB proof. Source PR508 arithmetic.
"""
from functools import lru_cache
from collections import Counter
import random,json
def macros(p,q,Rs):
    n=len(q);ops=[]
    def op(k,*a):ops.append((k,*a))
    def extract(a,b,with_rhs):
        layout=[]
        for d in range(n-1,-1,-1):
            assert len(a)==d+2 and len(b)==d+1
            if with_rhs:
                for r in Rs:
                    op('ix',b[d],r[d])
                    for j in range(d):op('mx',r[d],b[j],r[j])
            op('ix',b[d],a[d+1])
            if d:op('mx',a[d+1],b[d-1],a[d])
            op('ix',b[d],a[d])
            if d:op('conv',tuple(a[d:d+2]),tuple(b[:d]),tuple(a[:d]),0)
            layout.append((a,b,d));a,b=b,a[:d]
        assert len(a)==1 and not b
        return layout,a[0]
    def reverse_q(layout):
        Q=[a[d:d+2] for a,b,d in layout]
        for i in range(n//2):
            for x,y in zip(Q[i],Q[-1-i]):op('sw',x,y)
    def rebuild(layout,with_rhs):
        for a,b,d in reversed(layout):
            if with_rhs:
                for r in Rs:
                    for j in range(d):op('mx',r[d],b[j],r[j])
                    op('sx',b[d],r[d])
            if d:op('conv',tuple(a[d:d+2]),tuple(b[:d]),tuple(a[:d]),0)
            op('sx',b[d],a[d])
            if d:op('mx',a[d+1],b[d-1],a[d])
            op('sx',b[d],a[d+1])
    layout,g=extract(p,q,True);reverse_q(layout)
    for r in Rs:
        for i in range(n//2):op('sw',r[i],r[-1-i])
        for x in r:op('ix',g,x)
    rebuild(layout,True)
    layout2,g2=extract(p,q,False);assert layout==layout2 and g==g2
    reverse_q(layout2);rebuild(layout2,False)
    return ops
def inv(a):return ({'ix':'sx','sx':'ix'}.get(a[0],a[0]),*a[1:])
def canon(a):
    k,*x=a
    if k in ('mx','sw'):return (k,*sorted(x[:2]),*x[2:])
    if k=='conv' and x[0]>x[1]:return(k,x[1],x[0],x[2],x[3])
    return a
@lru_cache(None)
def support(a):
    k,*x=a
    if k=='conv':return set(x[0]+x[1]+x[2]),set(x[2])
    if k=='sw':return set(x),set(x)
    return set(x),{x[-1]}
def commute(a,b):
    ra,wa=support(a);rb,wb=support(b)
    if a[0] in ('conv','mx') and b[0] in ('conv','mx'):
        return not(wa&(rb-wb) or wb&(ra-wa))
    return not(wa&rb or wb&ra)
def simplify(ops):
    s=[];hits=[]
    for i,a in enumerate(ops):
        target=canon(inv(a));match=None
        for j in range(len(s)-1,-1,-1):
            if canon(s[j][1])==target:match=j;break
            if not commute(s[j][1],a):break
        if match is None:s.append((i,a))
        else:
            x=s.pop(match);assert all(commute(y,a) for _,y in s[match:])
            hits.append((x[0],i,len(s)-match,a))
    return [a for _,a in s],hits
def m(a,b):
    z=0
    while b:
        if b&1:z^=a
        a<<=1
        if a&4096:a^=0x1053
        b>>=1
    return z
def power(a,k):
    z=1
    while k:
        if k&1:z=m(z,a)
        a=m(a,a);k>>=1
    return z
def apply(s,ops):
    s=s[:]
    for k,*a in ops:
        if k=='sw':x,y=a;s[x],s[y]=s[y],s[x]
        elif k=='mx':x,y,z=a;s[z]^=m(s[x],s[y])
        elif k=='ix':x,y=a;assert s[x];s[y]=m(s[y],power(s[x],4094))
        elif k=='sx':x,y=a;s[y]=m(s[y],s[x])
        elif k=='conv':
            X,Y,Z,t=a
            for i,x in enumerate(X):
                for j,y in enumerate(Y):
                    z=i+j-t
                    if 0<=z<len(Z):s[Z[z]]^=m(s[x],s[y])
        else:raise ValueError(k)
    return s
p=list(range(0,35,2));q=list(range(1,35,2))
ops=macros(p,q,[list(range(36,70,2)),list(range(35,69,2))])
new,hits=simplify(ops)
assert len(ops)==958 and len(new)==946
assert [(a,b)for a,b,_,_ in hits]==[(396,438),(421,439),(809,810),(808,811),(807,812),(806,813)]
# Reversible fixed-profile test on random independent coefficient/payload words.
rng=random.Random(651018);ok=reject=0
while ok<128:
    x=[rng.randrange(4096)for _ in range(70)]
    try:y=apply(x,ops)
    except AssertionError:reject+=1;continue
    assert apply(x,new)==y and apply(y,[inv(a)for a in new[::-1]])==x
    ok+=1
    assert ok+reject<2048
# Certificate of the 17-point product decomposition for length 2 x length 16:
# polynomial degree at most 16. Verify every product basis pair.
L=[]
for a in range(17):
    coeff=[1];den=1
    for b in range(17):
        if a==b:continue
        newc=[0]*(len(coeff)+1)
        for j,c in enumerate(coeff):newc[j]^=m(b,c);newc[j+1]^=c
        coeff=newc;den=m(den,a^b)
    L.append([m(c,power(den,4094))for c in coeff])
for i in range(2):
    for j in range(16):
        for k in range(16):
            y=0
            for a in range(17):y^=m(power(a,i+j),L[a][k])
            assert y==int(i+j==k)
assert (2*(5+17))*42*2==3696
print(json.dumps(dict(source_macros=len(ops),new_macros=len(new),pairs=[list(x[:3]) for x in hits],random_word_checks=ok,zero_pivot_reject=reject,interpolation_basis_entries=512,paid_saved_per_converter=1848,whole_paid_saved=3696,official=False)))
