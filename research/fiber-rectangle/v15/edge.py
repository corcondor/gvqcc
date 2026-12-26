"""Exact dyadic Laguerre root brackets. Airy comparison is illustrative.

The only floating-point numbers are in the human-readable diagnostics.
Positive definiteness of xI-J is decided by integer leading minors.
"""
from fractions import Fraction as Q


def above(d, m, x):
    n, b = x.numerator, x.denominator
    p, t = 0, 1
    for j in range(1,d+1):
        p, t = t, (n-(2*j-1+m-d)*b)*t-(j-1)*(j-1+m-d)*b*b*p
        if t<=0:
            return False
    return True


def bracket(d,m):
    lo,hi = Q(0),Q(4*m)
    assert not above(d,m,lo) and above(d,m,hi)
    for _ in range(34):
        mid=(lo+hi)/2
        if above(d,m,mid):
            hi=mid
        else:
            lo=mid
    return m/hi,m/lo


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    print('d tau | exact success interval for sampler | approximate d^(2/3) times gap')
    for d in (8,27,64,125,216,343,512):
        for tau in (0,1):
            low,high=bracket(d,d+tau)
            assert Q(1,4)<low<high<1
            assert high-low<Q(1,10**9)
            scale=round(d**(1/3))**2
            assert scale**3==d*d
            print(d,tau,'|',low,high,'|',format(float(scale*(low-Q(1,4))),'.7f'))
