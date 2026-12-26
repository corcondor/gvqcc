"""Exact mass of the two central cells for the four-cycle perturbation.

All probabilities are counted by integers, then scaled for display. The four
inside signs and the two inside diagonals are positive before the flip.
"""
import argparse
import json
from fractions import Fraction
from functools import lru_cache
from math import comb, pi


def cells(m):
    if not 1 <= m <= 100:
        raise ValueError('finite demonstration: use 1 <= m <= 100 outside vertices')
    edges = comb(m, 2)
    total = 2**(3*m+edges)
    mass = [0, 0]
    parity = [0, 0]
    for k in range(m//2+1):
        # k vertices of each diagonal type (+,+), (+,-), after simultaneous sign reduction.
        d = k*(k-1)
        ways = comb(m,k)*comb(m-k,k)*2**(m-2*k)
        @lru_cache(None)
        def signs(s):
            # Target parity forces y=0 if s is even, y=1 if s is odd.
            target = (s+2*d+s%2)//2
            lo, hi = max(0,(target-s+1)//2), min(d,target//2)
            if lo>hi:
                return 0
            j=target-2*lo
            term=comb(d,lo)*comb(s,j)
            count=term
            for i in range(lo,hi):
                # Advance one step on the diagonal 2*i+j=target.
                term=term*(d-i)*j*(j-1)//((i+1)*(s-j+1)*(s-j+2))
                count+=term
                j-=2
            return count << (edges-d-s)
        rest = m-2*k
        for a in range(rest+1):
            for b in range(min(a,rest-a)+1):
                multiplicity = ways*comb(rest,a)*comb(rest-a,b)*(1 if a==b else 2)
                s = a*b+2*k*(a+b)
                mass[s%2] += multiplicity*signs(s)
                parity[s%2] += multiplicity
    x0 = sum(parity)
    if x0 != sum(comb(m,k)*comb(m-k,k)*6**(m-2*k) for k in range(m//2+1)):
        raise ArithmeticError('triangle marginal')
    return mass, total, parity


def summarize(m):
    mass,total,parity=cells(m)
    return {'outside':m, 'vertices':m+4, 'scaled_mass_00_04':
            [round(float(Fraction(x,total))*m**1.5, 9) for x in mass],
            'mass_ratio':round(mass[0]/mass[1],9) if mass[1] else None,
            'residue_0_given_triangle_0':round(parity[0]/sum(parity),9)}


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('m',nargs='*',type=int,default=[4,8,16,32,48,64])
    ms=args.parse_args().m
    print(json.dumps({'predicted_limits':[round(3/pi,9),round(1/pi,9)],
                      'exact_counts_rounded_for_display':[summarize(m) for m in ms]},indent=2))
