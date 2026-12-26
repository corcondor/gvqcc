"""Exact checks for finite.tex. Python 3.10+, no third-party packages.
Integer pairs are Gaussian integers in dimension 4 and Eisenstein integers
in dimension 3. No floating-point LP or eigensolver is trusted.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, comb
from pathlib import Path
import json


def norm(x):
    return sum(a*a+b*b for a,b in x)


def overlap(x,y):
    a=sum(u*r+v*s for (u,v),(r,s) in zip(x,y))
    b=sum(u*s-v*r for (u,v),(r,s) in zip(x,y))
    return a*a+b*b


def ququart():
    x=[(449,-186),(186,727),(77,186),(186,-355)]
    def phase(z,j):
        a,b=z
        return [(a,b),(-b,a),(-a,-b),(b,-a)][j%4]
    # Label 4r+s: shift s phases onto the vector cyclically shifted by r.
    orbit=[[phase(x[(t-r)%4],s*t) for t in range(4)] for r,s in product(range(4),repeat=2)]
    D=norm(x)
    assert all(norm(v)==D for v in orbit)
    assert all(overlap(u,v)<D**2 for u,v in combinations(orbit,2))
    def translate(i,j):
        return ((i//4+j//4)%4)*4+(i+j)%4
    def rep(S):
        return min(tuple(sorted(translate(i,j) for i in S)) for j in range(16))
    counts=Counter(rep(S) for S in combinations(range(16),6))
    assert len(counts)==511 and sum(counts.values())==8008
    checked=set()
    lower=F(1)
    for row in Path(__file__).with_name('dual4.txt').read_text().splitlines():
        key,*data=row.split()
        S=tuple(int(c,16) for c in key)
        assert S in counts and S not in checked and 0<len(data)<=32 and len(data)%8==0
        checked.add(S)
        z=list(map(int,data))
        columns=[list(zip(z[i:i+8:2],z[i+1:i+8:2])) for i in range(0,len(z),8)]
        denom=D*sum(norm(c) for c in columns)
        assert denom>0
        for i in S:
            a=sum(overlap(orbit[i],c) for c in columns)
            assert 109*a > 41*denom
            lower=min(lower,F(a,denom))
    assert checked==set(counts)
    return dict(norm_squared=D,six_sets=sum(counts.values()),orbits=len(counts),
                tested_inequalities=6*len(checked),least_ratio=str(lower),
                strict_bound='109/164')


# Entries a+bω, where ω²+ω+1=0.
zero=(0,0)
one=(1,0)

def prod(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c-b*d


def bar(x):
    return x[0]-x[1],-x[1]


def add(*args):
    return tuple(map(sum,zip(*args)))


def scalar(c,x):
    return c*x[0],c*x[1]


def inner(u,v):
    return add(*(prod(bar(a),b) for a,b in zip(u,v)))


def extmul(x,y):
    a,b=x;c,d=y
    return add(prod(a,c),scalar(3,prod(b,d))),add(prod(a,d),prod(b,c))


def hesse():
    U=[]
    for i,j in product(range(3),repeat=2):
        v=[zero,one,scalar(-1,[one,(0,1),(-1,-1)][j])]
        U.append(v[-i:]+v[:-i])
    lines=set();re16=Counter()
    for u,v in combinations(U,2):
        assert prod(inner(u,v),inner(v,u))==one
    for i,j,k in combinations(range(9),3):
        z=prod(prod(inner(U[i],U[j]),inner(U[j],U[k])),inner(U[k],U[i]))
        val=2*z[0]-z[1];re16[val]+=1
        if val==-2:lines.add((i,j,k))
    assert re16=={-2:12,1:72}
    quads=Counter()
    for S in combinations(range(9),4):
        num=sum(t in lines for t in combinations(S,3))
        assert num in (0,1)
        # Cauchy-Binet: determinant of the unnormalized frame is the sum
        # of its four 3-column Gram determinants.
        det=sum(8-6+2*prod(prod(inner(U[i],U[j]),inner(U[j],U[k])),inner(U[k],U[i]))[0]
                -prod(prod(inner(U[i],U[j]),inner(U[j],U[k])),inner(U[k],U[i]))[1]
                for i,j,k in combinations(S,3))
        assert det==12-3*num
        quads[det]+=1
    assert quads=={9:72,12:54}
    # Store 3 times success weights as a+b√3. Check the rank-one residual
    # with entries in Z[ω,√3], normalized by multiplying it by 6.
    w=[(0,0) if i in (0,1,3,4) else (0,1) if i==8 else (3,-1) for i in range(9)]
    B={}
    for i,j in product(range(3),repeat=2):
        R=[prod(v[i],bar(v[j])) for v in U]
        assert add(*R)==(6*int(i==j),0)
        B[i,j]=tuple(add((6*int(i==j and t==0),0),*(scalar(-w[k][t],R[k]) for k in range(9))) for t in range(2))
    assert B[2,2]==(zero,(2,0))
    for i,j in product(range(3),repeat=2):
        assert extmul(B[2,2],B[i,j])==extmul(B[i,2],B[2,j])
    assert add(*w)==(12,-3)
    return dict(triple_real_times_16=dict(re16),four_point_determinants=dict(quads),
                success_rows=5,failure_rank=1,optimal_success='(4-sqrt(3))/3')


def bound(d):
    m=d+1
    c=[(-1)**j*comb(m,j)*factorial(d)//factorial(d-j) for j in range(d+1)]
    # Bisection on the final interval of positivity. Above the largest zero
    # all coefficients of p(x+t) in t are positive, and conversely.
    def above(x):
        return all(sum(c[d-i]*comb(i,j)*x**(i-j) for i in range(j,d+1))>0 for j in range(d+1))
    lo,hi=F(0),F(4*m)
    assert above(hi) and not above(lo)
    for _ in range(24):
        mid=(lo+hi)/2
        if above(mid):hi=mid
        else:lo=mid
    R2=F((d-1)**2*(d*d-m),m*(d*d-1))
    # Assert rational lower bounds via exact comparisons, not rounded output.
    geom=next(j for j in range(10000,0,-1) if (F(10000,j)-1)**2>=R2)
    return dict(d=d,geometric_radical=str(R2),lower_floor_1e4=geom,
                laguerre_lower_floor_1e4=int(10000*m/hi))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    data=dict(hesse=hesse(),quartic_dimension=ququart(),finite=[bound(d) for d in range(3,11)])
    print(json.dumps(data,indent=2))
