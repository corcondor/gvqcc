"""GF(2) routines extracted and adapted from the earlier local-equations screen. Original builder Syed Asad Ali."""
from sym import State, ALL
from pathlib import Path
from functools import reduce
from operator import xor
import kickmix, sys


def solve(B,v):
    y=0
    while v:
        if not (u:=B.get(v.bit_length())):
            return None
        v^=u[0]
        y^=u[1]
    return y


def add(B,v,y):
    while v:
        if not (u:=B.get(v.bit_length())):
            B[v.bit_length()]=v,y
            return
        v^=u[0]
        y^=u[1]
    return y


def vec(k):
    return [j for j in range(k.bit_length()) if k>>j&1]


def mat(X):
    W={}
    for i,u in enumerate(X):
        add(W,u,1<<i)
    return W


def span(X):
    W=[0]
    for x in X:
        W+=[y^x for y in W]
    return W


def allsol(X,y):
    B={}
    null=[]
    for k,u in enumerate(X):
        v=add(B,u,1<<k)
        if v is not None:
            null.append(v)
    z=solve(B,y)
    if z is not None:
        for k in span(null):
            yield z^k


def quad(W):
    return [x&v for j,x in enumerate(W) for v in W[:j+1]]


def data(M):
    r,y,p,s,a,C,D=[sum(1<<l for l in vec(M) if l>>j&1) for j in range(7)]
    A=a&(M^p^s)
    c=C^A^M
    d=D^A^M
    b=(r^A^M)&(s^A^M)
    h=((r^s^d)&(c^d))^d
    F=(y&(M^A^b^h))^(b&h)
    T=(c&d&(A^p))^(A&(M^y))
    return [M,r,y,p,s,a,c,d],A,F,T


def wire(state,i):
    assert all(not m for m in state.q[i])
    return state.q[i].get(frozenset(),0)


def decompose(W,T):
    # Polarize the quadratic part. Remove one rank-two alternating block
    # at a time. The remaining diagonal and constant terms are affine.
    n=len(W)
    G=[(i,j) for i in range(n) for j in range(i+1,n)]+[(k,k) for k in range(n)]
    for f in allsol([W[i]&W[j] for i,j in G],T):
        q=[0]*n
        for x in vec(f):
            i,j=G[x]
            if i!=j:
                q[i]^=1<<j
                q[j]^=1<<i
        tot=[]
        v=T
        while any(q):
            a=next(z for z in q if z)
            b=q[(a&-a).bit_length()-1]
            tot.append((a,b))
            v^=reduce(xor,[W[i] for i in vec(a)])&reduce(xor,[W[i] for i in vec(b)])
            for i in vec(a):q[i]^=b
            for i in vec(b):q[i]^=a
        if len(tot)<=2:
            l=solve(mat(W),v)
            assert l is not None
            yield tot,l


