"""A posteriori certificate of the rank-one, nine-ray local theorem.
Only Python 3.10+ standard library; no solver and no floating point.
Rational input boxes come from Part XV. Read local28.tex for the proof.
"""
import json
import sys
from math import isqrt
from fractions import Fraction as Q
from itertools import product,permutations
from pathlib import Path

if not __debug__:
    raise RuntimeError('Do not turn off assertions')
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'v15'))
from tangent import root_box

SCALE=10**30

def up(n,d):
    return -((-n)//d)


class B:
    """Closed real interval; both endpoints have denominator SCALE."""
    __slots__=('a','b')
    def __init__(self,a,b=None):
        self.a=a;self.b=a if b is None else b
        assert type(self.a) is int and type(self.b) is int and self.a<=self.b
    @classmethod
    def exact(cls,q):
        z=Q(q)*SCALE
        return cls(z.numerator//z.denominator,up(z.numerator,z.denominator))
    def __add__(self,y):
        if type(y) is int:return B(self.a+y*SCALE,self.b+y*SCALE)
        return B(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return B(-self.b,-self.a)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        if type(y) is int:
            return B(self.a*y,self.b*y) if y>=0 else B(self.b*y,self.a*y)
        ab=self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b
        return B(min(ab)//SCALE,up(max(ab),SCALE))
    __rmul__=__mul__
    def __truediv__(self,y):
        if type(y) is int:y=B.exact(y)
        assert y.a*y.b>0
        return self*B(SCALE**2//y.b,up(SCALE**2,y.a))
    def sqrt(self):
        assert self.a>=0
        return B(isqrt(self.a*SCALE),isqrt(self.b*SCALE)+1)
    def mag(self):return max(abs(self.a),abs(self.b))
    def contains_zero(self):return self.a<=0<=self.b


def pair(x):return (x,B(0))
def conj(z):return z[0],-z[1]
def prod(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def realscale(t,x):return x[0]*t,x[1]*t
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def minus(x,y):return x[0]-y[0],x[1]-y[1]
def outer(x,y):return [[prod(v,conj(w)) for w in y] for v in x]
def flat(A):return [A[i][i][0] for i in range(3)]+[a for i in range(3) for a in A[i][(i+1)%3]]
def gram(x):return flat(outer(x,x))
def dg(x,y):return [a+b for a,b in zip(flat(outer(x,y)),flat(outer(y,x)),strict=True)]
def tr(A):return [list(z) for z in zip(*A,strict=True)]
def dot(x,y):return sum((a*b for a,b in zip(x,y,strict=True)),B(0))
def mat(A,M):
    C=tr(M)
    return [[dot(a,b) for b in C] for a in A]
def ident(n):return [[B.exact(int(i==j)) for j in range(n)] for i in range(n)]
def diff(A,M):return [[a-b for a,b in zip(x,y,strict=True)] for x,y in zip(A,M,strict=True)]
def frob2(A):return Q(sum(v.mag()**2 for row in A for v in row),SCALE**2)
def norm1(x):return Q(sum(a.mag() for a in x),SCALE)
def normInf(A):return max(map(norm1,A))
def load(a):
    if type(a) is int:return B.exact(Q(a,10**13))
    return list(map(load,a))
def units(n):return ident(n)
def axes(j):return [(B.exact(int(j==2*i)),B.exact(int(j==2*i+1))) for i in range(3)]

def base():
    r,p,c,k=[B(B.exact(v.lo).a,B.exact(v.hi).b) for v in root_box()]
    u=r*r;D=1+u
    assert D.a>278*SCALE//100 and D.b<280*SCALE//100
    d=D*((u-1)*D-(u*u+u-1)*c)/((u*u-u-1)*D+(1-u*u*u)*c)
    z=D-c-u*d;h=D-u*c-u*c*c/z
    e=(D*(1+B.exact(1)/u)-3*p)/((1+r/k)/u+u+r*k-1)
    s=(D-e*(1+r/k))/u;t=D-e*(u+r*k);m=k*s;n=t
    A=[(h-2*r*c*d/z)/3,(h+r*c*d/z)/3,(h+r*c*d/z)/3,c,d]
    H=[s*(2*m-n)/(3*m),s*(m+n)/(3*m),t*(2*n-m)/(3*n),t*(n+m)/(3*n),e]
    roots=[pair(B.exact(1)),(B.exact(-1)/2,B.exact(3).sqrt()/2),(B.exact(-1)/2,-B.exact(3).sqrt()/2)]
    X=[]
    for j in range(3):
        for v in roots:
            x=[pair(B(0)),pair(r),v];X.append(x[-j:]+x[:-j])
    sets=[];seen=set()
    for pat,weights in [('01236',A),('01346',H)]:
        for a,i,j,sg in product(range(3),range(3),range(3),[1,-1]):
            ids=[]
            for l0 in map(int,pat):
                l,s0=divmod(l0,3);ids.append(3*((l+a)%3)+(sg*s0+[i,j,-i-j][l])%3)
            key=tuple(sorted(ids))
            if key not in seen:
                sets.append(dict(zip(ids,weights,strict=True)));seen.add(key)
        assert len(sets)==(27 if pat=='01236' else 81)
    return r,p,D,X,sets


def gauge(r,X):
    # Lie derivative in the chart which fixes the second cyclic entry to r.
    G=[]
    for idx in range(8):
        col=[]
        for i,x in enumerate(X):
            if idx<2:
                y=[prod((B(0),B.exact(int(j==idx)-int(j==idx+1))),x[j]) for j in range(3)]
            else:
                a=(idx-2)//2;b=(a+1)%3
                z=(B.exact(1-idx%2),B.exact(idx%2))
                y=[pair(B(0))]*3;y[a]=prod(z,x[b]);y[b]=realscale(-1,prod(conj(z),x[a]))
            h=(i//3+1)%3
            for j in [(h+1)%3,(h+2)%3]:
                u=prod(x[j],y[h]);col.extend(minus(y[j],(u[0]/r,u[1]/r)))
        G.append(col)
    return tr(G)


def branch(X,D,p,row,R,U):
    J=sorted(row)
    assert len(J)==5 and all(w.a>2699*SCALE//10000 and w.b<62*SCALE//100 for w in row.values())
    assert (sum(row.values())-3*p).contains_zero()
    F=[[pair(D*int(i==j)) for j in range(3)] for i in range(3)]
    for a,w in row.items():
        for i,j in product(range(3),repeat=2):
            F[i][j]=minus(F[i][j],realscale(w,prod(X[a][i],conj(X[a][j]))))
    h=max(range(3),key=lambda i:F[i][i][0].a)
    assert all(F[h][h][0].a>F[j][j][0].b for j in range(3) if j!=h)
    s=F[h][h][0].sqrt();z=[(y[h][0]/s,y[h][1]/s) for y in F]
    assert all((a-b).contains_zero() for a,b in zip(gram(z),flat(F)))
    assert sum(gram(z)[:3]).b<22*SCALE//10
    H=tr([dg(z,axes(j)) for j in range(6)])
    jac=tr([gram(X[i]) for i in J]+tr(H))
    assert frob2(R)<Q('1.84')**2
    err=diff(ident(9),mat(jac,R))
    assert frob2(err)<Q('1e-10')**2
    # Domain displacement t -> flat derivative of the five projectors.
    L=[[B(0)]*36 for i in range(9)]
    for i in J:
        for j in range(4):
            col=dg(X[i],axes(2*((i//3+2+j//2)%3)+j%2))
            for u in range(9):L[u][4*i+j]=row[i]*col[u]
    # Gradient with the rational approximate inverse R, not the corrected one.
    c=[sum(col[:3])/(3*D) for col in tr(H)]
    grad=mat(mat([c],R[5:]),mat(L,U))[0]
    assert norm1(grad)<Q('0.8')
    # One right-inverse refinement for the separate first-order calculation.
    refined=mat(R,[[a+b for a,b in zip(x,y,strict=True)] for x,y in zip(ident(9),err,strict=True)])
    precise=mat(mat([c],refined[5:]),mat(L,U))[0]
    return flat(F),grad,precise


def main():
    cert=json.loads((HERE/'local28.json').read_text());assert cert['scale']==10**13
    U,M,P,R,GI,WI=[load(cert[k]) for k in ('U','M','P','R','G','W')]
    assert [len(x) for x in [U,M,P,R,GI,WI]]==[36,81,56,81,36,9]
    r,p,D,X,sets=base()
    assert normInf(diff(mat(tr(U),U),ident(28)))<Q('1e-9')
    G=gauge(r,X)
    assert normInf(diff(mat(GI,[a+b for a,b in zip(U,G)]),ident(36)))<Q('1e-9')
    W=tr([gram(x) for x in X])
    assert normInf(diff(mat(WI,W),ident(9)))<Q('1e-9') and frob2(WI)<Q('1.7')**2
    print('Slice: 36=28+8. Independent effects: 9. Gram and inverse defects < 1e-9.')
    A,grads,precise=zip(*(branch(X,D,p,row,C,U) for row,C in zip(sets,R,strict=True)))
    print('81 active branches: 27+54. 0.2699 < weight < 0.62. Right inverse errors < 1e-10.')
    Y=tr([[f[1]-f[0],f[2]-f[0]]+f[3:] for f in A])
    assert normInf(M)<Q('0.22')
    assert all(sum(c).mag()==0 for c in tr(M))
    assert frob2(M)<Q('.66')**2
    assert frob2(diff(mat(Y,M),ident(8)))<Q('1e-9')**2
    print('Mixing: exact zero column sums. Frobenius norm < 0.66. Right inverse error < 1e-9.')
    Wc=tr([[row.get(i,B(0))-p/3 for i in range(9)] for row in sets])
    H=load(cert['inverse']);witness=load(cert['witness'])
    proj=[[x-B.exact(Q(1,9)) for x in row] for row in ident(9)]
    assert all(sum(c).mag()==0 for c in tr(H))
    assert normInf(diff(mat(Wc,H),proj)) < Q('1e-9')
    assert normInf(H)<1
    for pi,(i,j) in zip(witness,permutations(range(9),2),strict=True):
        assert min(v.a for v in pi)>=SCALE//10**6 and (sum(pi)-1).mag()==0
        assert max((dot(row,pi)-B.exact(Q(469,2000)*(int(l==i)-int(l==j)))).mag()
                   for l,row in enumerate(Wc)) < SCALE//10**9
    print('72 roots: inradius >= 469/1000 in zero-sum L1, hence > 157/1000 in L2.')
    vals=[]
    for i,pi in enumerate(P):
        assert min(v.a for v in pi)>=1009*SCALE//10**6 and (sum(pi)-1).mag()==0
        assert norm1([dot(row,pi) for row in Y])<Q('1e-9')
        g=mat([pi],grads)[0]
        a=g.pop(i//2);val=(a if i%2==0 else -a)
        vals.append(Q(val.a,SCALE)-norm1(g))
    assert min(vals)>Q('0.00624')
    print('56 facets: floor >= 0.001009; balance error < 1e-9. Minimum linear score > 0.00624.')
    print('Minimum score rounded down in units of 1e-10:',int(min(vals)*10**10))
    return Y,precise

if __name__=='__main__':main()
