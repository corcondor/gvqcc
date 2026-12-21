"""Interval arithmetic for tangent.tex: no rounded data used as truth.
Only rational endpoints. Prove contraction, extend the 25 signs, check duality.
Run with Python 3.10+; do not disable assertions.
"""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError('Assertions required')


class Interval:
    def __init__(self,a,b=None):
        self.lo, self.hi = a, b if b is not None else a
        assert isinstance(self.lo,(Q,int)) and isinstance(self.hi,(Q,int)) and self.lo <= self.hi

    def __add__(self,b):
        if isinstance(b,Interval):return Interval(self.lo+b.lo,self.hi+b.hi)
        if not isinstance(b,(Q,int)):return NotImplemented
        return Interval(self.lo+b,self.hi+b)
    __radd__=__add__

    def __neg__(self):return Interval(-self.hi,-self.lo)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if isinstance(b,Interval):t=[self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi]
        elif isinstance(b,(int,Q)):t=[self.lo*b,self.hi*b]
        else:return NotImplemented
        return Interval(min(t),max(t))
    __rmul__=__mul__
    def __pow__(self,n):
        assert n>=0
        return self*(self**(n-1)) if n else 1
    def __truediv__(self,b):
        if isinstance(b,Interval):return self*b.inv()
        return self*Q(1,b)
    def inv(self):
        assert self.lo*self.hi>0
        return Interval(Q(1,self.hi),Q(1,self.lo))
    def __rtruediv__(self,b):return b*self.inv()
    def __abs__(self):return max(abs(self.lo),abs(self.hi))
    def __gt__(self,b):return self.lo>b
    def __lt__(self,b):return self.hi<b
    def __repr__(self):return f'[{self.lo},{self.hi}]'

class Jet:
    def __init__(self,v,d):self.v,self.d=v,d
    def __add__(self,b):
        if not isinstance(b,Jet):return Jet(self.v+b,self.d)
        return Jet(self.v+b.v,self.d+b.d)
    __radd__=__add__
    def __neg__(self):return Jet(-self.v,-self.d)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if not isinstance(b,Jet):return Jet(self.v*b,self.d*b)
        return Jet(self.v*b.v,self.v*b.d+self.d*b.v)
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,Jet):return Jet(self.v/b,self.d/b)
        return Jet(self.v/b.v,(self.d*b.v-self.v*b.d)/(b.v*b.v))
    def __rtruediv__(self,b):return Jet(b,0)/self


def values(x):
    r,p,c,k=x
    u=r*r;D=1+u
    # a positive L in the low region
    L=-((u*u-u-1)*D+(1-u*u*u)*c)
    N=-D*((u-1)*D-(u*u+u-1)*c)
    Z=D*L-c*L-u*N; H=(D-u*c)*Z-u*c*c*L
    f=H*L+c*Z*L+N*Z-3*p*Z*L
    L=k+r+u*u*k+u*r*k*k-u*k
    A=D*D-3*p*u
    N=k*A; S=D*L-(k+r)*A; T=u*(D*L-(u+r*k)*N); W=D*u*L-S-u*T
    m=r*k*S; n=r*T;P=4*r*k*N*W*u
    g=3*P-4*(m*m-m*n+n*n)
    return f,g

def system(x):
    # Of the last two variables, only c occurs in f and only k in g.
    f,g=values([Jet(v,int(i>=2)) for i,v in enumerate(x)])
    return [f.v,g.v,f.d,g.d]

def jacobian(x):
    cols=[[t.d for t in system([Jet(v,int(i==j)) for j,v in enumerate(x)])] for i in range(4)]
    return list(zip(*cols))

def solve(A,b):
    T=[[*a,v] for a,v in zip(A,b)]
    for i in range(len(A)):
        pivot=T[i][i]
        if isinstance(pivot,int):pivot=Q(pivot)
        T[i]=[v/pivot for v in T[i]]
        for j in range(len(A)):
            if i!=j:T[j]=[v-T[j][i]*w for v,w in zip(T[j],T[i])]
    return [row[-1] for row in T]


def root_box():
    x=[Q(s) for s in ('1.337101179601852976','.747068190505550047','.610359497514856465','1.069501963217287967')]
    delta=Q(1,10**17)
    box=[Interval(v-delta,v+delta) for v in x]
    M=jacobian(x)
    assert all(isinstance(y,(Q,int)) for row in M for y in row)
    assert max(map(abs,solve(M,system(x))))<delta/4
    rows=zip(*(solve(M,col) for col in zip(*jacobian(box))))
    for i,row in enumerate(rows):
        assert sum(abs(v-int(i==j)) for j,v in enumerate(row))<Q(1,2)
    return box


# Parameter-dependent signs in family.tex

from fractions import Fraction as F
from math import comb


class Poly(dict):
    # Bivariate polynomials in r,k; coefficients indexed by (degree r, degree k).
    def __add__(self, other):
        p = Poly(self)
        if not isinstance(other, Poly):
            other = {(0, 0): other}
        for ij, c in other.items():
            p[ij] = p.get(ij, 0) + c
            if not p[ij]:
                del p[ij]
        return p

    __radd__ = __add__

    def __mul__(self, other):
        p = Poly()
        if not isinstance(other, Poly):
            other = {(0, 0): other}
        for (i, j), a in self.items():
            for (k, l), b in other.items():
                key = i+k, j+l
                p[key] = p.get(key, 0) + a*b
                if not p[key]:
                    del p[key]
        return p

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return (-self)+other


def pullback(p, axis, lo, hi):
    """Clear denominators in x -> (lo+hi*x)/(1+x) or lo+x if hi=None."""
    n = max(ij[axis] for ij in p)
    out = Poly()
    for ij, c in p.items():
        a = ij[axis]
        b = 0 if hi is None else n-a
        for i in range(a+1):
            d = c*comb(a, i)*lo**(a-i)*(1 if hi is None else hi**i)
            for j in range(b+1):
                key = (ij[0], i+j) if axis else (i+j, ij[1])
                out[key] = out.get(key, 0) + d*comb(b, j)
    return out


def positive(p, lo, hi, left=0, right=0, skip=None):
    t = pullback(pullback(p, 0, lo, hi), 1, left, right)
    n = max(i for i, j in t)
    m = max(j for i, j in t)
    for i in range(n+1):
        if i==skip or (skip==-1 and i==n):continue
        for j in range(m+1):
            assert t.get((i,j), 0) > 0, (i,j,n,m,lo,hi,left,right)


r = Poly({(1,0): 1})
k = Poly({(0,1): 1})
u = r*r
D = 1+u
r0,q,c0,k0=root_box()
r1 = F(9, 5)

k1 = F(31, 20)


def triple(lo, hi, C, B, sign):
    L = sign*((u*u-u-1)*D*B + (1-u*u*u)*C)
    N = sign*D*((u-1)*D*B - (u*u+u-1)*C)
    Z = D*B*L - C*L - u*B*N
    H = (D*B-u*C)*Z - u*C*C*L
    positive(H*L+C*Z*L+N*B*Z-3*q*B*Z*L,lo,hi,skip=-1 if sign==-1 else None)
    for p in (C, L, N, Z, H-2*r*C*N*B):
        positive(p, lo, hi)


def arc():
    L = k+r+u*u*k+u*r*k*k-u*k
    A = D*D-3*q*u
    N = k*A
    S = D*L-(k+r)*A
    T = u*(D*L-(u+r*k)*N)
    W = D*u*L-S-u*T
    m = r*k*S
    n = r*T
    P = 4*r*k*N*W*u
    for p in (L,N,S,T,W,4*m*m-P,4*n*n-P,P-n*n):
        positive(p,r0,r1,1,k1)
    positive(P-m*m,r0,r1,1,F(23,20))
    positive(n-m,r0,r1,1,1)
    positive(m-n,r0,r1,F(23,20),F(23,20))
    positive(m*m-P,r0,r1,k1,k1)
    positive(3*P-4*(m*m-m*n+n*n),r0,r1,k0,k0,skip=0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run without -O')
    triple(1,r0,c0+F(11,20)*(r-r0),1,-1)
    triple(r1,None,2*r-1,2*r,1)
    arc()
    print('Root box (r,p,c,k):',r0,q,c0,k0)
    print('25 sign checks including two endpoint contacts: OK')

# Dual certificates for the five symmetry classes of five-sets
from itertools import combinations,product

class E:
    def __init__(self,a,b=0):self.a,self.b=a,b
    def __add__(self,z):return E(self.a+z.a,self.b+z.b)
    def __neg__(self):return E(-self.a,-self.b)
    def __sub__(self,z):return self+(-z)
    def __mul__(self,z):return E(self.a*z.a-self.b*z.b,self.a*z.b+self.b*z.a-self.b*z.b)
    def bar(self):return E(self.a-self.b,-self.b)
    def tr(self):return 2*self.a-self.b
    def norm(self):return self.a*self.a-self.a*self.b+self.b*self.b


def projections(r):
    out=[]
    for i,omega in product(range(3),[E(1),E(0,1),E(-1,-1)]):
        x=[E(0),E(r),omega]
        out.append(x[-i:]+x[:-i])
    return out


def dual(X,D,J,v):
    A=[]
    for i in J:
        x=X[i]
        y,z=[v[0]*x[j]-v[j]*x[0] for j in [1,2]]
        t=y.bar()*z
        A.append([y.norm(),z.norm(),t.tr(),(E(0,1)*t).tr()])
    a,b,c,d=solve(A,[D]*4)
    print('Tangent dual on',J,'checked by interval elimination')
    assert a>0 and a*b-E(c,d).norm()>0


def inactive(X,D,p,J,data):
    a,b,c,d,e,f,g,h,i=data
    u,v,w=E(d,e),E(f,g),E(h,i)
    assert a>0 and a*b>u.norm()
    assert a*b*c+(u*w*v.bar()).tr()>a*w.norm()+b*v.norm()+c*u.norm()
    for label in J:
        x,y,z=X[label]
        q=a*x.norm()+b*y.norm()+c*z.norm()+(x.bar()*u*y+x.bar()*v*z+y.bar()*w*z).tr()
        assert 3*p*q>D*(a+b+c)


def check():
    r,p,c,k=root_box()
    J=jacobian([r,p,c,k]);assert J[1][1]<0
    u=r*r;D=1+u;X=projections(r)
    d=D*((u-1)*D-(u*u+u-1)*c)/((u*u-u-1)*D+(1-u*u*u)*c)
    z=D-c-u*d
    dual(X,D,[6,0,1,2],[E(z),E(-r*d),E(-r*c)])
    e=(D*(1+1/u)-3*p)/((1+r/k)/u+u+r*k-1)
    S=(D-e*(1+r/k))/u;T=D-e*(u+r*k);W=D-S-u*T
    m=k*S;n=T
    assert 2*n>m.hi and 2*m>n.hi
    assert 4*e*k*W> (r*m*m).hi and 4*e*k*W>(r*n*n).hi
    b=E(T*((2*n-m)/(3*n)))+E(T*((m+n)/(3*n)))*E(-1,-1)
    dual(X,D,[0,3,1,4],[E(r*e*k),E(-r*e),E(-r)*b])
    inactive(X,D,p,[0,1,2,3,4],[4,39,63,0,0,12,12,0,0])
    inactive(X,D,p,[0,1,2,6,7],[3,11,2,0,-3,0,0,0,0])
    inactive(X,D,p,[0,1,3,4,8],[4,5,6,0,3,3,3,0,-4])
    covered=set()
    for J,a,b,c,sign in product(['01234','01267','01348','01236','01346'],range(3),range(3),range(3),[-1,1]):
        labels=[]
        for i in J:
            j,s=divmod(int(i),3)
            labels.append(3*((j+a)%3)+(sign*s+[b,c,-b-c][j])%3)
        covered.add(tuple(sorted(labels)))
    assert covered==set(combinations(range(9),5))

if __name__=='__main__':
    check()
    print('5 classes covering all 126 five-sets: OK')
