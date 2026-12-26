"""Verify nonuniform-price obstruction certificates without third-party code.
Complex numbers are pairs of Gaussian integers. Vectors and dual matrices
are stored with implicit denominators 10^6 and 10^10 respectively.
"""
from fractions import Fraction as F
from itertools import combinations,permutations
from pathlib import Path
import json


def add(terms):
    a=b=0
    for x,y in terms:
        a+=x;b+=y
    return a,b


def mul(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c


def bar(x):return x[0],-x[1]


def real(u):
    assert u[1]==0
    return u[0]


def vector(v,n):
    assert len(v)==2*n and all(type(x) is int for x in v)
    return list(zip(v[::2],v[1::2]))


def inner(v,w):return add(mul(bar(x),y) for x,y in zip(v,w,strict=True))


def pd(Y):
    for i in range(3):
        for j in range(3):assert Y[i][j]==bar(Y[j][i])
    for k in range(1,4):
        total=0
        for p in permutations(range(k)):
            sign=(-1)**sum(p[i]>p[j] for i,j in combinations(range(k),2))
            z=(sign,0)
            for i in range(k):z=mul(z,Y[i][p[i]])
            total+=z[0]
        assert total>0


def check(data,n):
    V=[vector(x,3) for x in data['vectors']]
    b=data['prices']
    assert len(V)==len(b)==n and all(type(i) is int and i>0 for i in b) and sum(b)==10**6
    pd([[add(mul(x[i],bar(x[j])) for x in V) for j in range(3)] for i in range(3)])
    # Full column rank of the projector list, invariant under whitening.
    G=[[F(real(mul(inner(x,y),inner(y,x)))) for y in V] for x in V]
    for i in range(n):
        assert G[i][i]>0
        for j in range(i+1,n):
            c=G[j][i]/G[i][i];G[j]=[v-c*u for v,u in zip(G[j],G[i])]
    ratios=[];minimum=None
    for J in combinations(range(n),5):
        d=vector(data['duals'][''.join(map(str,J))],9)
        Y=[d[3*i:3*i+3] for i in range(3)]
        pd(Y)
        t=[real(inner(v,[add(mul(x,y) for x,y in zip(row,v)) for row in Y])) for v in V]
        # In unnormalized units: v_i^* Y v_i >= b_i, i in J.
        slack=min(t[i]-10**16*b[i] for i in J)
        assert slack>0,(J,slack)
        minimum=min(minimum,slack) if minimum is not None else slack
        ratios.append(F(sum(t),10**22))
    assert max(ratios) < (F(77085,100000) if n==7 else F(76073,100000))
    print(n,'labels,',len(ratios),'dual supports, minimum slack',minimum,'/ 10^22; q <=',max(ratios))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must remain enabled')
    data=json.loads(Path(__file__).with_name('upper.json').read_text())
    for n in (7,8):check(data[str(n)],n)
