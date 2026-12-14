#!/usr/bin/env python3
"""Architecture-free InvSqrt bounds (all inputs and every random history).
Integer arithmetic for all certificates; floats are display only.
Requires numpy. This is a lower bound, NOT a circuit or optimality proof.
"""
import json
import math
from fractions import Fraction as F
from pathlib import Path
import numpy as np

N = 3*(2**10-2)**2
TICKS = 1 << 64
M = 1 << 61
L = F(1,8)
# Pinned official PASS receipt, both salts; conservative rounded-up comparator.
INCUMBENT = F(59861)


def table():
    # Identical integer target/tolerance definition as pinned official verifier.
    r = [math.isqrt((1<<130)//x) for x in range(1,N+1)]
    t = np.fromiter((((v+1)>>1)&(TICKS-1) for v in r), dtype=np.uint64, count=N)
    e = np.fromiter((v>>25 for v in r), dtype=np.uint64, count=N)
    return t,e


def packing(t,e):
    # One extra tick allows the verifier's real-phase rounding uncertainty.
    lo=65
    hi_tail=N-2**21
    q=t[lo-1:]; u=e[lo-1:]+1
    assert int(q[0]+u[0])<M and int(q[-1]-u[-1])>0
    gaps=q[:-1]-q[1:]
    assert np.all(gaps>u[:-1]+u[1:])
    # All selected codewords distinct. Tail > quarter of a 23-dimensional cube.
    assert N-hi_tail+1==2**21+1
    width=F(int(t[hi_tail-1])+int(e[hi_tail-1])+1-int(t[-1])+int(e[-1])+1,TICKS)
    gap=F(max(int(gaps.max()),M-int(q[0])+int(q[-1])),TICKS)
    delta=F(1,2300); g=F(1,600); tau=F(1,2**24)
    assert width<delta and gap<g and F(int(u.max()),TICKS)<tau
    # If all occupied Hamming weights have pairwise distance >=5,
    # a 10-cube has at most 254 chosen vertices.
    layer_max=max(sum(math.comb(10,i) for i in range(11) if mask>>i&1)
                  for mask in range(1<<11)
                  if all(j-i>=5 for i in range(11) for j in range(i+1,11)
                         if mask>>i&1 and mask>>j&1))
    assert layer_max==254 and layer_max<257
    # If m<=9 long angles, at most m+1 circular intervals cover all sums.
    bound_a=max((m+1)*((23-F(m,2))*delta+2*tau+g) for m in range(10))
    # With m>=10, a close pair of occupied weights gives |k*alpha|_L<=6 delta,
    # k=1..4, hence all sums lie in <=k intervals around a rational grid.
    bound_b=max(k*((23-F(m,2))*delta+F(6*m,k)*delta+2*tau+g)
                for m in range(10,24) for k in range(1,5))
    assert bound_a<L and bound_b<L
    return dict(tail_start=hi_tail,tail_count=N-hi_tail+1,
        distinct_targets=N-lo+1,tail_interval_turns=float(width),max_target_gap_turns=float(gap),
        delta=str(delta),gap_bound=str(g),layer_max=layer_max,
        small_m_cover_bound=str(bound_a),large_m_cover_bound=str(bound_b),
        small_m_cover_display=float(bound_a),large_m_cover_display=float(bound_b),
        circle_length=str(L),R_min=24)


def fwht(a):
    for k in range(len(a).bit_length()-1):
        h=1<<k; b=a.reshape(-1,2*h); l,r=b[:,:h].copy(),b[:,h:].copy()
        b[:,:h],b[:,h:]=l+r,l-r
    return a


def spectrum(t,e):
    # Full 21-bit input cube, with x=0 unspecified.
    n=1<<21
    a=np.zeros(n,dtype=np.uint64);a[1:]=t[:n-1]
    E=int(e[:n-1].sum(dtype=np.uint64))+n
    z=np.sort(fwht(a)[1:] & np.uint64(M-1))
    ext=np.concatenate([z,z+np.uint64(M)])
    ends=np.searchsorted(ext,z+np.uint64(2*E),side='right')
    K=int((ends-np.arange(n-1)).max());S=n-1-K
    assert S>0 and 2*E<M
    return dict(cube_bits=21,error_ticks=E,max_arc_count=K,required_Walsh_frequencies=S)


def ceil_log4_ratio(S,r):
    p=0
    while r*4**p<S:p+=1
    return p


def log2_lower(x,den=1000):
    # Exact rational inequality 2**(k/den) <= x; no floating-point logarithms.
    a=x.numerator**den; b=x.denominator**den
    lo=0;hi=max(1,(a.bit_length()-b.bit_length()+2))
    while lo+1<hi:
        k=(lo+hi)//2
        if a>=b<<k:lo=k
        else:hi=k
    assert a>=b<<lo and a<b<<(lo+1)
    return F(lo,den)


def cost_bounds(e,S):
    r_min=24
    p_plus_r=min(r+ceil_log4_ratio(S,r) for r in range(r_min,r_min+20))
    assert p_plus_r<=r_min+20
    tauN=F(int(e[-1]),TICKS)
    ell=log2_lower(F(r_min)/(F(22,7)*tauN))
    rotation_cost=F(14,100)*ell+F(53,40)
    C=F(p_plus_r)+(rotation_cost-1)*r_min
    assert rotation_cost>1
    Qexclude=(INCUMBENT//C)+1
    return dict(P_plus_R_min=p_plus_r,paid_lower_at_R33=ceil_log4_ratio(S,33),
        max_margin_ticks=int(e[-1]),log2_lower=str(ell),
        rotation_cost_lower_exact=str(rotation_cost),toffoli_equivalent_lower_exact=str(C),
        toffoli_equivalent_lower=float(C),comparator_cost=float(INCUMBENT),
        first_width_excluded=Qexclude,
        width_bounds=[dict(Q=q,lower=float(q*C),comparator_per_Q=float(INCUMBENT/q)) for q in (22,30,32,34,35,36,37,38,40,Qexclude-1,Qexclude)])


def main():
    t,e=table();a=packing(t,e);b=spectrum(t,e);c=cost_bounds(e,b['required_Walsh_frequencies'])
    out=dict(scope='Architecture-free necessary inequalities; all legal inputs and fixed histories. No KMB or optimality certificate.',N=N,packing=a,spectrum=b,cost=c)
    print(json.dumps(out,indent=2));Path(__file__).with_name('geometry_bound_receipt.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
