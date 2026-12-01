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
# Rebuild exact #511 arithmetic schedule independently from the pinned macros.
import hashlib
def sha(x):return hashlib.sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()
def mulpoly(a,b):
    p=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):p[i+j]^=m(x,y)
    return p
@lru_cache(None)
def lag(r):
    result=[]
    for x in range(r):
        p=[1];den=1
        for y in range(r):
            if x!=y:p=mulpoly(p,[y,1]);den=m(den,x^y)
        result.append(tuple(m(v,power(den,4094))for v in p))
    return result
def get(v,i):return v[i] if 0<=i<len(v) else 0
@lru_cache(None)
def rank(a,b,k,t):
    lens=[a+b-1,b+t-1,a+t-1];w=min(range(3),key=lambda j:lens[j])
    n=0
    for x,p in enumerate(lag(lens[w])):
        if w==0:l,s,z=[power(x,i)for i in range(a)],[power(x,i)for i in range(b)],[get(p,k+i)for i in range(t)]
        elif w==1:l,s,z=[get(p,k+t-1-i)for i in range(a)],[power(x,i)for i in range(b)],[power(x,i)for i in range(t)]
        else:l,s,z=[power(x,i)for i in range(a)],[get(p,k+t-1-i)for i in range(b)],[power(x,i)for i in range(t)]
        n+=bool(any(l)and any(s)and any(z))
    return n
def conversion(m0=17):
    d=2*m0+1;p=list(range(0,d,2));q=list(range(1,d,2));n=list(range(d,2*d,2));r=list(range(d+1,2*d,2));u=2*d
    ops=[]
    def op(k,*a):ops.append((k,*a))
    for i in range(m0):op('recipmx',p[m0],p[i],q[i])
    op('ix',p[m0],n[m0])
    for i in range(m0):op('mx',n[m0],p[i],n[i])
    ops.extend(macros(p,q,[r,n[:m0]]))
    for i in range(m0):op('recipmx',p[m0],p[i],q[i])
    op('ix',p[0],n[0])
    for i in range(1,m0):op('mx',n[0],p[i],n[i])
    op('sx',p[m0],n[0])
    for i in range(m0-1):op('sw',n[i],n[i+1])
    L=[u]+list(reversed(q));op('one',u)
    Y=tuple(reversed(p[:-1]))
    @lru_cache(None)
    def best(lo,hi):
        if hi-lo==1:return 0,[('ix',p[m0],L[lo])]
        opts=[]
        for mid in range(lo+1,hi):
            lc,lop=best(lo,mid);rc,rop=best(mid,hi)
            X=tuple(L[lo:mid]);Z=tuple(L[mid:hi]);Y0=Y[:hi-lo-1];k=mid-lo-1
            direct=sum(0<=i+j-k<len(Z)for i in range(len(X))for j in range(len(Y0)))
            opts.append((lc+rc+min(direct,rank(len(X),len(Y0),k,len(Z))),lop+[('conv',X,Y0,Z,k)]+rop))
        return min(opts,key=lambda x:x[0])
    _,laurent=best(0,m0+1);ops.extend(laurent)
    op('xor',r[0],n[m0])
    for i in range(m0):op('mx',L[i+1],n[i],n[m0])
    op('conv',tuple(L[:m0]),tuple(reversed(r)),tuple(reversed(n[:m0])),0)
    @lru_cache(None)
    def upper(lo,hi):
        if hi-lo==1:return 0,[('sx',L[0],r[lo])]
        opts=[]
        for mid in range(lo+1,hi):
            a,left=upper(lo,mid);b,right=upper(mid,hi);cross=[];cost=0
            for k0 in range(2):
                A=[i for i in range(lo,mid)if i%2==k0];B=[i for i in range(mid,hi)if i%2==k0]
                if not A or not B:continue
                s,t=len(A),len(B);X=tuple(L[1:s+t]);Y=tuple(r[i]for i in B[::-1]);Z=tuple(r[i]for i in A[::-1]);k=t-1
                cost+=min(s*t,rank(len(X),t,k,s));cross.append(('conv',X,Y,Z,k))
            cross.append(('xor',r[mid],r[mid-1]));opts.append((a+b+cost,left+cross+right))
        return min(opts,key=lambda x:x[0])
    hi=(m0-1)//2
    ops.extend([('frob',L[j],1)for j in range(hi+1)]+upper(0,m0)[1]+[('frob',L[j],-1)for j in reversed(range(hi+1))])
    op('conv',tuple(L[:m0]),tuple(reversed(n[:m0])),tuple(reversed(r)),0)
    for k,*a in reversed(laurent):op({'ix':'sx','sx':'ix'}.get(k,k),*a)
    op('one',u)
    order=[None]*d;order[0]=n[m0];order[1::2]=n[:m0];order[2::2]=r
    slots=list(range(d,2*d));cur=slots[:]
    for i,x in enumerate(order):
        j=cur.index(x)
        if i!=j:op('sw',slots[i],slots[j]);cur[i],cur[j]=cur[j],cur[i]
    return ops
def inverse(a):
    k,*x=a
    if k=='frob':return(k,x[0],(-x[1])%12)
    return({'ix':'sx','sx':'ix'}.get(k,k),*x)
oldcanon=canon
def canon(a):
    if a[0]=='frob':return(a[0],a[1],a[2]%12)
    return oldcanon(a)
@lru_cache(None)
def support(a):
    k,*x=a
    if k=='conv':return set(x[0]+x[1]+x[2]),set(x[2])
    if k in ('frob','one'):return{x[0]},{x[0]}
    if k=='sw':return set(x),set(x)
    return set(x),{x[-1]}
ADD=('conv','mx','recipmx','xor','one')
def commute(a,b):
    ra,wa=support(a);rb,wb=support(b)
    if a[0] in ADD and b[0] in ADD:return not(wa&(rb-wb)or wb&(ra-wa))
    return not(wa&rb or wb&ra)
def cancel(ops):
    s=[];hits=[]
    for i,a in enumerate(ops):
        target=canon(inverse(a));match=None
        for j in range(len(s)-1,-1,-1):
            if canon(s[j][1])==target:match=j;break
            if not commute(s[j][1],a):break
        if match is None:s.append((i,a))
        else:s.pop(match);hits.append(i)
    return [a for i,a in s]
import collections
def rw(op):
    r,w=support(op);ad=op[0]in ADD
    if ad:
        k,*a=op
        if k=='conv':assert not((set(a[0])|set(a[1]))&w)
        elif k in ('mx','recipmx','xor'):assert not(set(a[:-1])&w)
        r=r-w
    return sum(1<<i for i in r),sum(1<<i for i in w),ad
def graph(ops):
    a=[rw(o)for o in ops];edges=[];anc=[0]*len(a)
    for i,(r,w,ad)in enumerate(a):
        ds=[j for j,(s,v,bd)in enumerate(a[:i])if w&s or v&r or (w&v and not(ad and bd))]
        cover=0;row=[]
        for j in reversed(ds):
            if cover>>j&1:continue
            row.append(j);cover|=(1<<j)|anc[j]
        anc[i]=cover;edges.append(sorted(row))
    return edges
def step(op,active):
    k,*a=op;cost=0
    if k in ('ix','sx','recipmx'):
        if active!=a[0]:cost=1;active=a[0]
    elif k in ('mx','xor','one','conv'):
        _,w=support(op)
        if active in w or(k=='conv' and set(a[0])&set(a[1])):active=None
    elif k=='sw':
        if active==a[0]:active=a[1]
        elif active==a[1]:active=a[0]
    return active,cost
def count(ops,order):
    active=None;v=0
    for i in order:active,c=step(ops[i],active);v+=c
    return v
def schedule(ops,dep,seed):
    n=len(ops);rng=random.Random(seed);succ=[[]for _ in ops];deg=list(map(len,dep));depth=[0]*n
    for i,ds in enumerate(dep):
        for j in ds:succ[j].append(i)
    for i in range(n-1,-1,-1):depth[i]=max([depth[j]+1 for j in succ[i]]or[0])
    ready={i for i in range(n)if not deg[i]};order=[];active=None;total=0
    weight=rng.choice([0,0.01,.03,.1,.3,1]);jitter=rng.choice([0,.01,.1,1,3]);progress=rng.choice([0,.001,.01,.1]);preserve=rng.choice([0,1,3,10]);mode=rng.randrange(3)
    while ready:
        def score(i):
            a,c=step(ops[i],active);k=ops[i][0];hit=(k in ('ix','sx','recipmx') and not c);kill=(active is not None and a is None)
            unlock=sum(deg[j]==1 for j in succ[i]);prio=depth[i]*weight-i*progress+unlock*.02+rng.random()*jitter
            return prio+preserve*hit-2*preserve*kill-c*preserve+(0.2 if mode==1 and k=='sw' else 0)
        i=max(ready,key=score);ready.remove(i);order.append(i);active,c=step(ops[i],active);total+=c
        for j in succ[i]:
            deg[j]-=1
            if not deg[j]:ready.add(j)
    assert len(order)==n
    return total,order
ops=cancel(conversion())
assert len(ops)==1224 and sha(ops)=='a2baa334695604f56206c407f4dc436a2cf049dd32161809f750a910fd958255',(len(ops),sha(ops))
expected=[('cc2f2b71e288c171e3f04e207d871d6e64c58d58979cc586a274a1b36ec26fad','ee1341a3335548116666eb5370841961bb2664fb1eae98f7b2543b694bdd54b8'),('59eaed9a47fdc8ebaa2e7afd8cd5e8680c3c5a074c09c7223203ce01c70535fb','b95ea049f099ac8e2d8b9b94ac93ebf4187c58404a81c0db0c44b2918a6953c3')]
for rev in (False,True):
    x=ops[::-1]if rev else ops;g=graph(x)
    assert sum(map(len,g))==2190 and sha(g)==expected[int(rev)][0]
    c,o=schedule(x,g,0 if rev else 2);pos={i:j for j,i in enumerate(o)}
    assert sorted(o)==list(range(len(x))) and all(pos[j]<pos[i]for i,ds in enumerate(g)for j in ds)
    # Check all inverted pairs, not just transitive reduction.
    assert all(commute(x[i],x[j])for i in range(len(x))for j in range(i+1,len(x))if pos[i]>pos[j])
    assert count(x,range(len(x)))==71 and count(x,o)==c==70 and sha(o)==expected[int(rev)][1],(rev,c,sha(o))
    print(json.dumps(dict(reverse=rev,macros=len(x),edges=2190,old_cache=71,new_cache=70,order_sha256=sha(o))))
assert 2*(71-70)*64==128
