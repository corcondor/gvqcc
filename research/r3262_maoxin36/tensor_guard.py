#!/usr/bin/env python3
"""Exact ANF interval screening on c04bf1d0, no approximate substitutions."""
from pathlib import Path
import sys,json
from collections import Counter
from build_deferred import read,sha
data=Path(sys.argv[1]).read_bytes()
assert sha(data)=="c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87"
_,_,ops=read(data)
def mul(a,b):
    out=set()
    for x in a:
        for y in b:
            z=x|y
            if z in out: out.remove(z)
            else: out.add(z)
    return out
def step(q,o):
    t,w,*_=o
    if t==17:q[w[0]]^={0}
    elif t==33:q[w[1]]^=q[w[0]]
    elif t==34:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
    elif t==49:q[w[2]]^=mul(q[w[0]],q[w[1]])
    elif t==50:
        z=mul(q[w[0]],q[w[1]]^q[w[2]])
        q[w[1]]^=z;q[w[2]]^=z
    else:raise ValueError(o)
def span(q):
    basis={}
    for p in q:
        p={x for x in p if x.bit_count()>1}
        while p:
            u=max(p)
            if u in basis:p^=basis[u]
            else:basis[u]=p;break
    return len(basis),max((x.bit_count() for p in basis.values() for x in p),default=1)
hist=Counter();hits=[]
for i,o in enumerate(ops):
    if o[0] not in (49,50):continue
    q=[{1<<j} for j in range(36)];k=0
    for j in range(i,min(i+300,len(ops))):
        t=ops[j]
        if t[0] not in (17,33,34,49,50):break
        step(q,t)
        if t[0] not in (49,50):continue
        k+=1
        if k>1:
            r,d=span(q);hist[(k,r,d)]+=1
            if r<k:hits.append([i,j,k,r,d])
        if k==8 or sum(map(len,q))>10000:break
assert sum(hist.values())==1024 and len(hits)==117
def gf2rank(rows):
    b={}
    for u in rows:
        while u:
            k=u.bit_length()-1
            if k in b:u^=b[k]
            else:b[k]=u;break
    return len(b)
def polar(p):
    r=[0]*36
    for m in p:
        if m.bit_count()==2:
            a,b=[j for j in range(36) if m>>j&1]
            r[a]^=1<<b;r[b]^=1<<a
    return gf2rank(r)
results=[]
for a,b in [(21195,21207),(21195,21223),(21207,21223)]:
    q=[{1<<j} for j in range(36)]
    for o in ops[a:b+1]:step(q,o)
    results.append(polar(q[34]))
assert results==[4,6,4]
report={"source_sha256":sha(data),"windows":sum(hist.values()),"rank_deficient":len(hits),"polar_ranks":results,"hits":hits,"accepted_saving":0}
Path("tensor_guard_receipt.json").write_text(json.dumps(report,indent=2))
print(json.dumps({k:v for k,v in report.items() if k!="hits"}))
