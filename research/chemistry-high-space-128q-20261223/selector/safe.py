"""Exact product feasibility in the fixed, row-adjusted head span."""
import sys, os, json, random, subprocess, math
from pathlib import Path
from collections import Counter
import numpy as np
ks = list(map(int,sys.argv[1:]))
sys.argv[1:]=[os.environ['ANGLE_PARENT']]
from solve import Bank, C, M, rx, bs, add, red, apply, rank, tr
from inner import null

def low(x):return sum(1<<i for i in range(x,1219,16))
L=list(map(low,range(16)))
def independent(Y):return [a for a,t in bs(Y).values()]
def quotient(B):return {i:(a,0) for i,(a,t) in B.items()}

def products(B, keep, X, Y):
    """Affine pairs. Reject using 64 linear combinations of the full checks.
    The projection cannot lose any actual zero. Validate survivors on the full system.
    """
    n=len(X)-1
    assert n<=25
    idx=lambda i,j:i*(i+1)//2+j
    T=quotient(B); cols=[]
    gen=random.Random(177)
    for i in range(n+1):
        for j in range(i+1):
            p=X[i]&Y[j]
            if i!=j:p^=X[j]&Y[i]
            r,m=red(T,p&keep)
            if r:
                q=gen.getrandbits(64)
                add(T,r,q);m^=q
            cols.append(np.uint64(m))
    d=n//2
    def table(I):
        z=np.zeros(1<<len(I),dtype=np.uint64)
        for i,p in enumerate(I):
            w=z[:1<<i].copy()^cols[idx(p,p)]^cols[idx(n,p)]
            for j,q in enumerate(I[:i]):
                w.reshape(-1,2<<j)[:,1<<j:]^=cols[idx(p,q)]
            z[1<<i:2<<i]=w
        return z
    Z=table(list(range(d)))
    W=table(list(range(d,n)))^cols[-1]
    cross=[]
    for i in range(d,n):
        t=np.zeros(1<<d,dtype=np.uint64)
        for j in range(d):t.reshape(-1,2<<j)[:,1<<j:]^=cols[idx(i,j)]
        cross.append(t)
    for i in range(len(W)):
        h=i^(i>>1)
        if i:Z^=cross[(i&-i).bit_length()-1]
        for s in np.flatnonzero(Z==W[h]):
            m=(h<<d)|int(s)|(1<<n)
            x=apply(X,m);y=apply(Y,m)
            if not red(B,x&y&keep)[0]:yield x,y

def one(B,keep,K,x,ys,need,eligible):
    """For y in span(ys), solve y*(x+k) in the projected target, k in K."""
    if len(ys)<=7:
        selected=range(1<<len(ys))
    else:
        T=quotient(B)
        data=[len(ys),len(K),0]
        for y in ys:
            for a in K+[x]:
                r,m=red(T,a&y&keep)
                if r:
                    q=1<<(len(T)-len(B))
                    add(T,r,q);m^=q
                assert m.bit_length()<=256
                data.extend(m>>(64*i)&((1<<64)-1)for i in range(4))
        raw=subprocess.check_output(['./first'],input=' '.join(map(str,data)).encode())
        selected=list(map(int,raw.split()))
    for mask in selected:
        y=apply(ys,mask)
        if not need(y):continue
        T=quotient(B);N=[]
        for a in K:
            r,m=add(T,y&a&keep,a)
            if not r:N.append(m)
        r,m=red(T,x&y&keep)
        if r:continue
        if not eligible(y):continue
        assert len(N)<=15, (len(N),hex(mask),y.bit_count(),hex(y))
        for i in range(1<<len(N)):
            yield x^m^apply(N,i),y

def case(k):
    b=Bank(k);p=json.load(open('results.json'))[str(k)]
    opts=json.load(open(f'opt{k}.json'))
    P=b.B[:];P[17+b.sel]=0
    c1=b.x
    c3=next(int(x[1:])for x in b.cls if x.startswith('s')and len(b.cls[x])==3)
    cb=next(x for x in range(1,16)if x not in (c1,c3) and
            any((rx(u,x)^rx(u,0)) not in (0,C)for u in P))
    assert 0 not in b.rows and b.rows==p['rows']
    keep=M^sum(1<<(16*y+c1)for y in b.rows)
    B=bs(v&keep for v in P)
    assert len(B)==len(P)-1
    # Only suffix controls and its residual linear outputs are required.
    # Their projected span (including the 17 given inputs) already equals B.
    coeff=P.copy()
    coeff[17+b.sel]=low(c1) if b.flip else 0
    control=[apply(coeff,m)&keep for pair in b.uv[b.nh:] for m in pair]
    residual_outputs=[apply(coeff,m)&keep for m in tr(b.S[:len(P)],30)]
    given=[v&keep for v in P[:17]]
    assert all(not red(B,v)[0] for v in control+residual_outputs)
    assert rank(given+control+residual_outputs)==len(B)
    norm=lambda v:v^apply(L,v&65535)
    V=independent([norm(v)for v in P])
    assert len(V)+16==len(B)
    assert all(rank([rx(v,x) for x in range(16)if x not in (cb,c1,c3)])<=1 and
               all(rx(v,x)==rx(v,0) for x in range(16)if x not in (cb,c1,c3)) for v in V)
    assert all(v>>1216 in (0,7) for v in V)
    assert all(c>2 for c in (c1,c3,cb))
    reduced=k in (3,10)
    columns=[c1] if reduced else [c1,c3]
    def diff(v):
        w=norm(v&keep)
        return sum(((rx(w,col)^rx(w,0))&rx(keep,col))<<(76*i) for i,col in enumerate(columns))
    def complete(v):
        w=norm(v)
        return sum((rx(w,col)^rx(w,0))<<(76*i) for i,col in enumerate(columns))
    assert all(complete(v)==0 for v in P[:17])
    assert rank(P[:17])==17
    D=list(map(diff,V))
    K=[apply(V,t)for t in null(D)]+[low(i)for i in (c1,c3,cb)if i not in columns]
    # On this instance the projected zero-difference coordinates in the OLD basis
    # have zero differences on the omitted rows too.
    assert all(complete(w)==0 for w in K)
    count0=math.prod(map(len,opts))
    original=[int(v,16)^(1<<(17+b.sel))for v in p['relaxed']['changes']]
    assert all(t in row for t,row in zip(original,opts))
    assert all(len(row)==len(set(row)) for row in opts)
    def decode(z):
        r,m=red(B,z&keep);assert not r
        return m
    for v in L:
        a=decode(v)
        assert apply(P,a)==v
        assert all((a&t).bit_count()%2==0 for row in opts for t in row)
    def compatible(x,y,choices,relax):
        z=x&y
        a,c,d=map(decode,[x,y,z])
        assert x==apply(P,a) and y==apply(P,c)
        if relax:
            w=apply(P,d)
            return [[t for t in row if (((((x>>(r*16+c1))^(a&t).bit_count()) &
                ((y>>(r*16+c1))^(c&t).bit_count())) ^ ((w>>(r*16+c1))^(d&t).bit_count()))&1)==0]
                for r,row in zip(b.rows,choices)]
        residual=apply(P,d)^z
        return [[t for t in row if not ((t&a).bit_count()&1 or (t&c).bit_count()&1 or
               ((t&d).bit_count()^(residual>>(r*16+c1)))&1)] for r,row in zip(b.rows,choices)]
    T=bs(D)
    def step(extra,choices):
        check=diff if extra else complete
        known=bs(list(map(check,extra)))
        offsets=[low(i)for i in columns]+extra
        passing=[]
        counts=Counter()
        def consider(x,y):
            if not red(known,check(x&y))[0]:return
            counts['tested']+=1
            allowed=compatible(x,y,choices,extra)
            if all(allowed):
                counts['passing']+=1
                assert extra or apply(P,decode(x&y))==x&y
                passing.append((norm(x&y),allowed))
        for i in range(1,1<<len(offsets)):
            for j in range(i):
                if j and i^j<i:continue
                # Step 2 must also retest products that do not use the first
                # generator, because it permits changes on omitted entries.
                x=apply(offsets,i);y=apply(offsets,j)
                if not j:
                    V0=quotient(T);ys=[]
                    for a in K:
                        r,m=add(V0,diff(x&a),a)
                        if not r:ys.append(m)
                    if not any(red(known,check(x&a))[0] for a in ys):continue
                    for a,c in one(B,keep,K,x,ys,lambda t:red(known,check(x&t))[0],lambda a:extra or all(any((decode(a)&t).bit_count()%2==0 for t in row)for row in choices)):consider(a,c)
                else:
                    V0=quotient(T);N=[]
                    width=len(K)
                    for ii,a0 in enumerate([diff(y&t)for t in K]+[diff(x&t)for t in K]):
                        r,m=add(V0,a0,1<<ii)
                        if not r:N.append(m)
                    r,m=red(V0,diff(x&y))
                    if r:continue
                    X=[apply(K,h&((1<<width)-1))for h in N+[m]]
                    Y=[apply(K,h>>width)for h in N+[m]]
                    X[-1]^=x;Y[-1]^=y
                    if not red(known,check(X[-1]&Y[-1]))[0] and all(not red(known,check(a&y)^check(c&x))[0]for a,c in zip(X[:-1],Y[:-1])):continue
                    for a,c in products(B,keep,X,Y):consider(a,c)
        return passing,dict(counts)
    hits,c1stat=step([],opts)
    ret=dict(columns=columns,space=len(B),target_rank=len(T),combinations=count0,first=c1stat)
    if hits:
        x,choices=hits[0]
        assert all(complete(t)==complete(x) and w==choices for t,w in hits)
        ret['first_combinations']=math.prod(map(len,choices))
        ret['original_works']=all(t in row for t,row in zip(original,choices))
        hits,c2stat=step([x],choices)
        ret['second']=c2stat
        assert not hits
    assert ret["target_rank"]>len(hits)+1
    return ret
if __name__=='__main__':
    out={}
    for k in ks or (2,3,4,6,8,9,10,12,13,14):
        out[k]=case(k)
        print(k,out[k],file=sys.stderr,flush=True)
    print(json.dumps(out,indent=2))
