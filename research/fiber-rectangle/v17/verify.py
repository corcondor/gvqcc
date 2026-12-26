"""Exact finite verification for core.tex and cubes.tex, no dependencies."""
import json
from itertools import product, combinations
from collections import Counter
from fractions import Fraction as Q
from math import gcd, prod


def defects(m):
    # A triangle with unsigned endpoint features B and K=0.
    I=range(m)
    gauges={((x+y)%m,(x+z)%m,(y+z)%m) for x,y,z in product(I, repeat=3)}
    assert all((sum(v)%gcd(2,m)==0)==(v in gauges) for v in product(I, repeat=3))
    # The two-site cyclic second difference has both nondegenerate increments 1.
    flat={(x,y) for x,y in product(I, repeat=2) if (2*x-2*y)%m==0}
    assert len(flat)//m==m**3//len(gauges)==gcd(m,2)
    # Oriented alternating labels on the six-cycle, as row + column gauges.
    # Fix one vertex gauge. Injectivity then gives m^5 distinct edge labelings.
    cycle=set()
    for xs in product(I, repeat=5):
        x=(0,)+xs
        w=tuple((x[j]+x[(j+1)%6])%m for j in range(6))
        assert sum((-1)**j*w[j] for j in range(6))%m==0
        cycle.add(w)
    assert len(cycle)==m**5
    return dict(labels=m,triangle=m**3//len(gauges),cyclic=len(flat)//m,
                hexagon=m**6//len(cycle),after_cycle_test=1)


def masks(n):return range(1<<n)


def sub(m):return (i for i in masks(m.bit_length()) if i&m==i)


def difference(f,F,x):
    # reset each selected coordinate to zero in every subset of F
    return sum((-1)**i.bit_count()*f[x & ~i] for i in sub(F))


def faces():
    # Three variables: forbid 01 and 12; permitted maximal scopes 02 and 1.
    # Work mod 4 to retain nonzero torsion and a non-field setting.
    all_sites=masks(3);forbidden=[3,6]
    kernels=0;hist=Counter()
    for f in product(range(4),repeat=8):
        coeff=[difference(f,s,s)%4 for s in all_sites]
        assert all(sum(coeff[s] for s in sub(x))%4==f[x] for x in all_sites)
        vals=tuple(coeff[s] for s in [3,6,7]);hist[vals]+=1
        vanish=all(difference(f,F,x)%4==0 for F in forbidden for x in all_sites)
        assert vanish==(not any(vals))
        kernels+=vanish
    assert len(hist)==64 and set(hist.values())=={1024} and kernels==1024
    return dict(tables=sum(hist.values()),independent_interactions=3,gauge_size=kernels,
                signatures=len(hist))


def cubic():
    # x,y,z in F_2 encoded by bits. f=-1 just at 111.
    f=[1]*7+[-1];G=range(8)
    def delta(u,h):return [u[x^h]*u[x] for x in G]
    def purity(u):
        gram=[[sum(u[x^y]*u[z^y] for y in G) for z in G] for x in G]
        return Q(sum(x*x for row in gram for x in row),8**4)
    cut=Q(sum(sum(f[x+2*y]*f[z+2*y] for y in range(4))**2
              for x,z in product(range(2),repeat=2)),64)
    # Directly test all 2^6 boxes and all 8^4 translation cubes.
    box=Q(sum(prod(f[a+2*b+4*c] for a,b,c in product(t[:2],t[2:4],t[4:]))
              for t in product(range(2),repeat=6)),64)
    flat=Counter();negative=0
    for h in G:
        flat[purity(delta(f,h))]+=1
        for a,b in product(G,repeat=2):
            d=delta(delta(delta(f,h),a),b)
            assert len(set(d))==1
            negative+=d.count(-1)
    u3=Q(8**4-2*negative,8**4)
    assert cut==Q(5,8) and box==Q(3,4) and u3==Q(11,32)
    assert sum(p*n for p,n in flat.items())/8==u3
    return dict(cut=str(cut),box3_power8=str(box),U3_power8=str(u3),U4_power16=1,
                sum_matrix_purities={str(p):n for p,n in flat.items()},negative_corners=negative)


def smith():
    # Coordinate slices of xyz/8: compare image size by enumeration and by gcd.
    ranks=[]
    for h in range(8):
        r=len({h*x%8 for x in range(8)})
        assert r==8//gcd(8,h);ranks.append(r)
    box=sum(Q(1,r) for r in ranks)/8
    assert box==Q(5,16)
    # Full translation experiment: contracted Hessian has zero diagonal.
    counts=Counter()
    for a,b,c in product(range(8),repeat=3):
        n=len({((c*y+b*z)%8,(c*x+a*z)%8,(b*x+a*y)%8)
               for x,y,z in product(range(8),repeat=3)})
        counts[n]+=1
    # Check synchronized recovery, not just direct computation of the table.
    profiles=[(0,2,2),(0,1,2),(1,1,2),(1,1,1)]
    def law(indices):
        pts=[tuple(Q(1,2**sum(max(0,e-s) for s in profiles[i])) for e in (1,2)) for i in indices]
        moments={(a,b):sum(x**a*y**b for x,y in pts)/len(pts) for a,b in product(range(4),range(7))}
        def indicator(e,j):
            co=[Q(1)];t=Q(1,2**j)
            for k in range(3*e+1):
                if j==k:continue
                v=Q(1,2**k);new=[Q(0)]*(len(co)+1)
                for i,c in enumerate(co):
                    new[i]-=c*v/(t-v);new[i+1]+=c/(t-v)
                co=new
            return co
        for j,l in product(range(4),range(7)):
            v=sum(c*d*moments[a,b] for a,c in enumerate(indicator(1,j)) for b,d in enumerate(indicator(2,l)))
            assert v==Q(pts.count((Q(1,2**j),Q(1,2**l))),len(pts))
        return moments
    A,B=law([0,3]),law([1,2]);assert all(A[k]==B[k] for k in A if 0 in k)
    assert A[1,1]!=B[1,1]
    return dict(coordinate_ranks=ranks,box3_power8=str(box),translation_ranks=dict(sorted(counts.items())),
                U3_power8=str(sum(Q(n,r) for r,n in counts.items())/512),
                synchronized_purities=[str(A[1,1]),str(B[1,1])])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    print(json.dumps(dict(obstructions=[defects(n) for n in (2,3,4,8)],face_test=faces(),
                          binary_cubic=cubic(),mod8_cubic=smith()),indent=2))
