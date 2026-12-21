"""Analytic checks on C/(Z+iZ). Standard Python; floating point, not proofs.

The elliptic field and the finite-band test are different inputs. In the
latter, start from real-space samples, apply actual differentiation and
integration matrices and unwrap the resulting phases before reconstruction.
"""
from cmath import sin as csin, cos as ccos, exp, phase
from math import pi, sin, sqrt, gcd
from itertools import product


def e(x):return exp(2j*pi*x)


def theta(z):
    # theta_1(pi*z | i) and its first three z derivatives.
    T=[0j]*4
    for m in range(9):
        k=(2*m+1)*pi
        s,c=csin(k*z),ccos(k*z)
        a=2*(-1)**m*exp(-pi*(m+.5)**2)
        for j,v in enumerate([s,c,-s,-c]): T[j]+=a*k**j*v
    return T


_,der,_,der3=theta(0)

def elliptic(z):
    f,a,b,c=theta(z)
    return (a/f)**2-b/f+der3/(3*der),3*a*b/f**2-c/f-2*(a/f)**3


def degree(n):
    def density(z):
        w,v=elliptic(z)
        return abs(v)**2/(pi*(1+abs(w)**2)**2)
    return sum(density(complex((i+.5)/n-.5,(j+.5)/n-.5))
               for i,j in product(range(n),repeat=2))/n**2


def elliptic_tests():
    X=[.13+.07j,.28-.11j,.41+.03j];Y=[.34+.09j,.19-.17j,.09+.21j]
    def table(u,v):return der**2*theta(u+v)[0]*theta(u-v)[0]/(theta(u)[0]*theta(v)[0])**2
    A=[[table(u,v) for v in Y] for u in X]
    assert max(abs(table(u,v)-(elliptic(v)[0]-elliptic(u)[0])) for u,v in product(X,Y))<1e-10
    a,b,c=A
    det=sum(a[j]*(b[(j+1)%3]*c[(j+2)%3]-b[(j+2)%3]*c[(j+1)%3]) for j in range(3))
    assert abs(det)<1e-8
    rect=a[0]*b[1]-a[1]*b[0]
    assert abs(rect)>1 and abs(rect-(elliptic(X[0])[0]-elliptic(X[1])[0])*(elliptic(Y[0])[0]-elliptic(Y[1])[0]))<1e-9
    print('Elliptic addition table: rank 2 checks passed; absolute minor %.6f'%abs(rect))
    for n in (32,64,128):
        v=degree(n);print('Midpoint grid %3d x %3d: degree integral %.9f'%(n,n,v))
    assert abs(v-2)<1e-8


def transpose(A):return list(zip(*A))
def mul(A,B):
    cols=transpose(B)
    return [[sum(a*b for a,b in zip(row,col,strict=True)) for col in cols] for row in A]
def both(A,F,B):return mul(mul(A,F),transpose(B))
def err(A,B):return max(abs(a-b) for x,y in zip(A,B) for a,b in zip(x,y))
def mat(K,symbol):
    n=2*K+1
    row=[sum(symbol(m)*e(m*j/n) for m in range(-K,K+1))/n for j in range(n)]
    return [[row[(a-b)%n] for b in range(n)] for a in range(n)]


def demo(K,a,b):
    def h(m,x):return x if m==0 else (e(m*x)-1)/(2j*pi*m)
    def grid(fun):return [[fun(i/n,j/n) for j in range(n)] for i in range(n)]
    n=2*K+1; d=mat(K,lambda m:2j*pi*m)
    J=lambda x:mat(K,lambda m:h(m,x))
    inv=lambda x:mat(K,lambda m:1/h(m,x))
    shift=lambda x:mat(K,lambda m:e(m*x)-1)
    f=grid(lambda x,y:2+.42*e(x).real+.29*e(2*y).imag+.14*e(2*x-3*y).real+.02*e(K*(x+y)).real)
    L=both(J(a),f,J(b))
    assert err(both(shift(a),f,shift(b)),both(J(a),both(d,f,d),J(b)))<1e-11
    W=[[e(t.real) for t in row] for row in L]
    # Fix one principal argument; traverse a spanning tree on the grid.
    q=[[0.]*n for j in range(n)];q[0][0]=phase(W[0][0])/(2*pi)
    for i,j in product(range(n),repeat=2):
        if i+j:
            x,y=(i,j-1) if j else (i-1,j)
            q[i][j]=q[x][y]+phase(W[i][j]/W[x][y])/(2*pi)
    for i,j in product(range(n),repeat=2):
        for x,y in [((i+1)%n,j),(i,(j+1)%n)]:
            assert abs(q[x][y]-q[i][j]-phase(W[x][y]/W[i][j])/(2*pi))<1e-10
    mean=sum(map(sum,q))/n**2
    deg=min(range(-4,5),key=lambda n:abs(mean-n*a*b-round(mean-n*a*b)))
    offset=round(deg*a*b-mean)
    lift=[[v+offset for v in row] for row in q]
    assert deg==2 and err(L,lift)<1e-11
    assert err(both(inv(a),lift,inv(b)),f)<1e-8
    peak=grid(lambda x,y:e(K*(x+y)))
    gain=max(abs(v) for row in both(inv(a),peak,inv(b)) for v in row)
    assert abs(gain-kappa(K,a)*kappa(K,b))<1e-7
    print('K=%d, sides %.8f,%.8f: degree %d, field error <1e-8, peak gain %.6f'%(K,a,b,deg,gain))


def kappa(K,a):
    return max(pi*m/abs(sin(pi*m*a)) for m in range(1,K+1))


def main():
    elliptic_tests()
    g=(sqrt(5)-1)/2
    print('K  return   fixed_gain   optimal_gain  clock_error')
    for K in (3,5,8,13,21,34):
        D=(K+1)//2
        r=min(abs(g*g*j-round(g*g*j)) for j in range(1,2*D+1))
        assert abs(r-abs(K*g-round(K*g)))<1e-12
        amp=kappa(K,g)**2
        assert abs(amp/(pi*K/sin(pi*r))**2-1)<1e-10
        # Diagonal clock and cyclic shift: compare each nonzero matrix entry.
        m=round(K*g*g)
        dev=max(abs(e(m*((i+1)%K)/K)-e(g*g)*e(m*i/K)) for i in range(K))
        assert abs(dev-2*sin(pi*r/K))<1e-11
        print('%2d %.7f %12.4f %12.4f %.8f'%(K,r,amp,(pi*K)**2,dev))
    for K in range(1,51):
        choices=[c for c in range(1,2*K,2) if gcd(c,2*K)==1 and kappa(K,c/(2*K))<=pi*K+1e-10]
        assert choices==sorted({1,2*K-1})
    demo(8,g,g);demo(8,1/16,1/16)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
