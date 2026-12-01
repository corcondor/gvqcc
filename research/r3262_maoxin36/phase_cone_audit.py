#!/usr/bin/env python3
"""State-erasure cones and joint phase ANF, using exact c04bf1d0 tape."""
import sys,json,itertools
from pathlib import Path
from collections import Counter
from build_deferred import read,sha
data=Path(sys.argv[1]).read_bytes()
assert sha(data)=="c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87"
_,_,ops=read(data)
scopes=[];stack=[]
for op,w,m,b,a in ops:
    if op==129:stack.append(b)
    scopes.append(frozenset(stack+([b] if b is not None else [])))
    if op==1:stack.pop()
hits=[]
for i,(op,w,m,b,a) in enumerate(ops):
    if op&127!=49:continue
    src=scopes[i];d=1<<w[2];ph=[]
    for j in range(i+1,min(i+6000,len(ops))):
        u,v,k,z,_=ops[j];t=u&127;active=scopes[j]<=src
        if t in (64,65,66,80) and k in src:break
        if t==80 and d>>v[0]&1:
            if not active:break
            ph.append(j);d^=1<<v[0]
        elif t in (0,16,32,48,19) and any(d>>a&1 for a in v):
            if t==19:break
            ph.append(j)
        elif t in (33,49) and any(d>>a&1 for a in v[:-1]):
            if t==49 or not active:break
            d^=1<<v[-1]
        elif t in (34,50) and any(d>>a&1 for a in v):
            if t==50:break
            if ((d>>v[0])^(d>>v[1]))&1:
                if not active:break
                d^=(1<<v[0])|(1<<v[1])
        if not d:
            hits.append((i,j,ph));break
assert len(hits)==166
def mul(a,b):
    r=set()
    for x in a:
        for y in b:
            z=x|y
            if z in r:r.remove(z)
            else:r.add(z)
    return r
def run(a,b,g,skip):
    q=[{1<<i} for i in range(36)]
    bits={g:{0}};phase=set();stack=[{0}]
    for i in range(a,b+1):
        if i in skip:continue
        op,w,m,c,_=ops[i];t=op&127
        if c is not None and c not in bits:bits[c]={1<<(36+c)}
        G=stack[-1] if c is None else mul(stack[-1],bits[c])
        if t==1:
            if op==129:stack.append(G)
            else:stack.pop()
        elif t in (17,33,49):
            for k in w[:-1]:G=mul(G,q[k])
            q[w[-1]]^=G
        elif t in (0,16,32,48):
            for k in w:G=mul(G,q[k])
            phase^=G
        elif t==80:
            coin={1<<(36+m)}
            phase^=mul(mul(G,coin),q[w[0]])
            q[w[0]]^=mul(G,q[w[0]])
            bits[m]=mul(G,coin)^mul({0}^G,bits.get(m,set()))
        elif t==66:bits[m]=bits.get(m,set())^G
        else:raise ValueError((i,op))
    return q,phase,bits
def quartic(a,b,g,skip):
    q,p,bs=run(a,b,g,set())
    r,s,bt=run(a,b,g,skip)
    assert q==r and bs==bt
    d=p^s
    assert all(m.bit_length()<=36 for m in d) # independent of new measurement history
    D={m for m in d if m.bit_count()==4}
    v=sorted({i for m in D for i in range(36) if m>>i&1})
    basis={};w=[]
    for t in itertools.combinations(v,3):
        k=sum(1<<i for i in t);row=0
        for u in D:
            if u&k==k:row^=u^k
        rr=sum(1<<i for i,j in enumerate(v) if row>>j&1)
        z=rr
        while z:
            k=z.bit_length()-1
            if k in basis:z^=basis[k]
            else:basis[k]=z;w.append((t,rr));break
    return dict(start=a,end=b,guard=g,variables=v,rank=len(basis),independent_rows=w,
        quartic_monomials=sorted(sum(1<<i for i,j in enumerate(v) if u>>j&1) for u in D),
        degree_histogram=dict(Counter(m.bit_count() for m in d)),same_state_and_classical=True,
        measurement_independent_phase_debt=True)
q1=quartic(22306,22395,1262,{22310,22320,22330,22364,22377,22390})
q2=quartic(24185,24252,1399,{24192,24205,24232,24248})
assert q1["rank"]==6 and q2["rank"]==4
assert [r for t,r in q1["independent_rows"]]==[40,4,242,196,180,97]
report=dict(source_sha256=sha(data),cone_count=len(hits),cones=hits,quartic_groups=[q1,q2],accepted_paid_saving=0)
Path("phase_cone_receipt.json").write_text(json.dumps(report,indent=2))
print(json.dumps({k:v for k,v in report.items() if k!="cones"}))
