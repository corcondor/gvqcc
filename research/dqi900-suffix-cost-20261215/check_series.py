"""An in-place inverse of a normalized truncated series over GF(2^12).
This file implements the field-level schedule independently of KMB.
"""
from functools import lru_cache
from collections import Counter
import random
import json
A=[];L=[-1]*4096
x=1
for _ in range(4095):
    assert L[x]==-1
    L[x]=len(A);A.append(x)
    x=(x<<1)^(0x1053 if x&2048 else 0)
assert x==1
A*=2
def mul(x,y):return A[L[x]+L[y]] if x and y else 0
def add(xs):
    r=0
    for u in xs:r^=u
    return r
def dot(row,x):return add(mul(c,x[w]) for w,c in row)
def inv(x):
    assert x
    return A[4095-L[x]]
@lru_cache(None)
def table(n):
    # Moment matrix. Its inverse maps the diagonals to rank-one coefficients.
    rows=[[A[(i*j)%4095] for j in range(n)]+[int(i==j) for j in range(n)] for i in range(n)]
    for j in range(n):
        e=next(i for i in range(j,n) if rows[i][j])
        rows[j],rows[e]=rows[e],rows[j]
        rows[j]=[mul(v,inv(rows[j][j])) for v in rows[j]]
        for i in range(n):
            if i==j:continue
            a=rows[i][j]
            rows[i]=[v^mul(a,w) for v,w in zip(rows[i],rows[j])]
    assert all(rows[i][j]==(i==j) for i in range(n) for j in range(n))
    return [r[n:] for r in rows]
def groups(n,k,odd):
    for p in range(2 if odd else 1):
        src=list(range(p,k,2 if odd else 1))[::-1]
        dst=[i for i in range(k,n) if not odd or i%2!=p]
        if src and dst:yield src,dst
@lru_cache(None)
def best(n,odd):
    if n<2:return 0,0
    return min((best(k,odd)[0]+best(n-k,odd)[0]+sum(len(I)+len(J)-1 for I,J in groups(n,k,odd)),
                k) for k in range(1,n))
def triangular(U,D,odd,fast):
    """U <- U*(1+D). D contains positive diagonals, only odd powers when odd.
       Input U indices need not be contiguous in the physical tape.
    """
    n=len(U)
    if n<2:return []
    if not fast:
        return [([(U[j],1)],[(D[i-j],1)],[(U[i],1)],odd) for i in reversed(range(n))
                for j in range(i) if i-j in D]
    total,k=best(n,odd)
    ops=triangular(U[k:],D,odd,fast)
    for I,J in groups(n,k,odd):
        m=len(I)+len(J)-1
        terms=table(m)
        diag=[D[J[0]-I[0]+(2 if odd else 1)*i] for i in range(m)]
        for t,row in enumerate(terms):
            X=[(U[i],A[t*j])for j,i in enumerate(I)]
            Z=[(U[i],A[t*j])for j,i in enumerate(J)]
            # The sparse diagonals are squared values. Take square roots of
            # interpolation coefficients so a single Frobenius can follow the sum.
            Y=[(d,A[(L[c]*2048)%4095] if odd else c) for d,c in zip(diag,row) if c]
            ops.append((X,Y,Z,odd))
    ops+=triangular(U[:k],D,odd,fast)
    assert total==len(ops)
    return ops
def schedule(W,fast=True):
    """W[0] has coefficient 1. It is never used as a scratch register."""
    if len(W)<2:return []
    E=W[::2];O=W[1::2]
    tri=triangular(O,dict(enumerate(E)),False,fast)
    # In the forward direction, U/D is the inverse order of U*D.
    ops=tri[::-1]+schedule(E,fast)
    ops += [([],[ (O[j],1) ],[(E[i],1)],True) for j,i in enumerate(range(1,len(E),2))]
    ops += triangular(E[1:],{2*j+1:v for j,v in enumerate(O)},True,fast)[::-1]
    return ops+tri
def execute(ops,s):
    s=s.copy()
    for X,Y,Z,sq in ops:
        u=dot(X,s) if X else 1
        v=dot(Y,s)
        d=mul(u,mul(v,v) if sq else v)
        for w,c in Z:s[w]^=mul(d,c)
    return s
def reference(s):
    y=[1]
    for i in range(1,len(s)):
        y.append(add(mul(s[j],y[i-j])for j in range(1,i+1)))
    return y
def count(ops):return sum(bool(x)for x,*_ in ops)
def check():
    rng=random.Random(109671)
    results={}
    for n in range(1,71):
        fast,raw=[schedule(list(range(n)),a)for a in (True,False)]
        for X,Y,Z,sq in fast:
            sets=[{k for k,c in u}for u in (X,Y,Z)]
            assert all(len(u)==len(v) for u,v in zip(sets,[X,Y,Z]))
            assert len(set.union(*sets))==sum(map(len,sets)) and 0 not in set.union(*sets)
        for j in range(12):
            s=[1]+[rng.randrange(4096) if j else 0 for _ in range(n-1)]
            y=reference(s)
            assert execute(fast,s)==execute(raw,s)==y and execute(fast[::-1],y)==s
        results[n]=dict(scalar=count(raw),cut=count(fast),free_squares=len(fast)-count(fast))
    return results
if __name__=='__main__':print(json.dumps(check()))
