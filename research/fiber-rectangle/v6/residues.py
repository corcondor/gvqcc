"""Local-limit lattice weights of one fixed, nonempty edit (lattice.tex, Corollary 3).
No simulation: the bias is obtained by binary quadratic elimination.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import argparse
import json
from pathlib import Path
from anchors import normalize


def bias(const, linear, pairs):
    """Mean sign of an F2 quadratic; eliminate a pair at a time."""
    scale=Q(1)
    while pairs:
        i,j=min(pairs)
        # Write as R + xi xj + xi A + xj B. Sum over xi,xj gives (-1)^AB/2.
        a={v if u==i else u for u,v in pairs if i in (u,v)}-{j}
        b={v if u==j else u for u,v in pairs if j in (u,v)}-{i}
        a0,b0=i in linear,j in linear
        linear=linear-{i,j}
        pairs={e for e in pairs if i not in e and j not in e}
        const ^= a0 and b0
        if a0: linear ^= b
        if b0: linear ^= a
        for u in a:
            for v in b:
                if u==v: linear ^= {u}
                else: pairs ^= {tuple(sorted((u,v)))}
        scale/=2
    return Q(0) if linear else (-scale if const else scale)


def classify(h, outside, flip, negative, triangle_change):
    if not (2<=h<=50 and outside>=0 and isinstance(triangle_change,int)):
        raise ValueError('Require 2..50 core vertices, nonnegative outside size and integer triangle target')
    F,H=normalize(h,[flip,negative])
    if not F:raise ValueError('The edit must be nonempty')
    def e(a,b):return (min(a,b),max(a,b))
    def sign(a,b):return -1 if e(a,b) in H else 1
    def odd(a,b):return e(a,b) in F
    def response(order):
        edges=[e(u,v) for u,v in zip(order,order[1:]+order[:1])]
        return (sum(i in F for i in edges)%2)*prod(sign(*i) for i in edges)
    c3=sum(response(t) for t in combinations(range(h),3))
    c4=sum(response(t) for a,b,c,d in combinations(range(h),4)
           for t in [(a,b,c,d),(a,b,d,c),(a,c,b,d)])
    m,x=outside,triangle_change
    Astar=sum(sign(*g) for g in F)
    even=all(sum(i in g for g in F)%2==0 for i in range(h))
    d3=4 if even else 2
    d4=8 if even and len(F)%2==0 else 4
    result={'core':h,'outside':m,'d3':d3,'d4':d4,'internal_change':[c3,c4],
            'triangle_residue':(c3+m*Astar)%d3, 'target_x':x, 'rectangle_weights':{}}
    if (x-c3-m*Astar)%d3:return result
    y0=((m+h-3)*x)%4
    if d4==4:
        result['rectangle_weights']={y0:'1'}
        return result
    W={(a,c):sum(sign(a,b)*sign(b,c) for b in range(h) if b not in (a,c) and
                 odd(a,b)!=odd(b,c)) for a,c in combinations(range(h),2)}
    if any(w%2 for w in W.values()):raise ArithmeticError('even-degree condition')
    def bit(S):
        v=m*sum(W.values())-2*sum(w for (i,j),w in W.items() if (i in S)!=(j in S))
        T=[m-2*(i in S) for i in range(h)]
        offset=c4+v+sum(sign(i,j)*T[i]*T[j] for i,j in F)-(x-c3)
        if (offset-y0)%4:raise ArithmeticError('incompatible mod-four condition')
        return ((offset-y0)//4)%2
    constant=bit(set())
    linear={i for i in range(h) if bit({i})!=constant}
    beta=bias(constant,linear,set(F))
    result['rectangle_weights']={y0:str((1+beta)/2),y0+4:str((1-beta)/2)}
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',help='JSON input, for example square.json')
    print(json.dumps(classify(**json.loads(Path(parser.parse_args().file).read_text())),indent=2))
