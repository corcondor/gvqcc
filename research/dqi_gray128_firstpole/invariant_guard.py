"""Exact classical admission predicate; NOT a quantum-rank implementation."""
from random import Random
import json
F=4096; M=4095; EXP=[]; LOG=[-1]*F; a=1
for i in range(M):
    assert LOG[a]<0; LOG[a]=i; EXP.append(a); a<<=1
    if a&F: a^=0x1053
assert a==1; EXP*=2
def mul(a,b): return EXP[LOG[a]+LOG[b]] if a and b else 0
def inv(a): assert a; return EXP[M-LOG[a]]
def filtered(s):
    assert len(s)==70
    return [a^b for a,b in zip(s,s[1:])]
def rank(t):
    assert len(t)==69
    h=[t[i:i+35] for i in range(35)];r=0
    for j in range(35):
        p=next((k for k in range(r,35) if h[k][j]),None)
        if p is None:continue
        h[r],h[p]=h[p],h[r]; row=h[r]; u=inv(row[j])
        for k in range(r+1,35):
            other=h[k]; v=mul(other[j],u)
            if v:
                for i in range(j,35): other[i]^=mul(v,row[i])
        r+=1
        if r==35:break
    return r
def admit(s): return rank(filtered(s))<=34
def moments(E):
    s=[0]*70
    for x,e in E.items():
        u=mul(x,e)
        for j in range(70):s[j]^=u;u=mul(u,x)
    return s
def shift(s,f,c=1): return [a^(c if f else 0) for a in s]
def test():
    rng=Random(34671);n=0;changes=0;full=0;with1=0
    for w in range(36):
        for case in range(32):
            xs=rng.sample(range(2,F),w)
            if w and case%2==0:xs[0]=1
            E={x:rng.randrange(1,F) for x in xs};s=moments(E);t=filtered(s)
            r=rank(t); assert r==len(E)-int(1 in E)
            f=r<=34;c=rng.randrange(1,F);ss=shift(s,f,c); assert filtered(ss)==t and shift(ss,f,c)==s
            ee=E.copy()
            if f:
                ee[1]=ee.get(1,0)^c
                if not ee[1]:ee.pop(1)
            assert len(ee)<=35 and moments(ee)==ss
            mask={x:rng.randrange(F) for x in E.keys()|ee.keys()}
            p=sum((e&mask[x]).bit_count() for x,e in E.items())&1
            q=sum((e&mask[x]).bit_count() for x,e in ee.items())&1
            assert p^q==((c&mask.get(1,0)).bit_count()&1)*f
            n+=1; changes+=f;full+=r==35;with1+=1 in E
    rec=dict(cases=n,rank_full=full,admitted=changes,root1_present=with1,rank_errors=0,legal_errors=0,involution_errors=0,phase_errors=0)
    print(json.dumps(rec));return rec
if __name__=='__main__':test()
