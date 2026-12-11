"""Recover the fixed projective scale multiplying the phase polynomial."""

import argparse
from functools import reduce
import json
from pathlib import Path
import random

from residues import divide, eval_at, gf, product, scaled, sqrt, xor


def polynomial_gcd(a,b):
    while b:
        a,b = b,divide(a,b)[1]
    return scaled(a,gf.pw(a[-1],-1))


def polynomial_square(poly):
    if not poly:
        return []
    result = [0]*(2*len(poly)-1)
    for i,z in enumerate(poly):
        result[2*i] = gf.m(z,z)
    return result


def scale_polynomial(points,values):
    out = []
    for i,(x,y) in enumerate(zip(points,values,strict=True)):
        term = [1]
        coefficient = 1
        for other in points[:i]:
            term = product(term,[other,1])
            coefficient = gf.m(coefficient,x^other)
        out = xor(out,scaled(term,gf.m(y^eval_at(out,x),gf.pw(coefficient,-1))))
    return out


def factor_unique(poly):
    rng = random.Random(4501500)
    factors = []
    f = poly
    for degree in range(1,len(poly)):
        if len(f)<2:
            break
        target = [0,1]
        for _ in range(12*degree):
            target = divide(polynomial_square(target),f)[1]
        block = polynomial_gcd(f,xor(target,[0,1]))
        if len(block)<=1:
            continue
        stack = [block]
        while stack:
            current = stack.pop()
            if len(current)==degree+1:
                factors.append(current)
                continue
            for _ in range(128):
                u = [rng.randrange(4096) for _ in range(len(current)-1)]
                trace = []
                for _ in range(12*degree):
                    trace = xor(trace,u)
                    u = divide(polynomial_square(u),current)[1]
                child = polynomial_gcd(current,trace)
                if 1<len(child)<len(current):
                    stack.extend((child,divide(current,child)[0]))
                    break
            else:
                raise ValueError("Unable to split a distinct-degree factor")
        f = divide(f,block)[0]
    return factors


def squarefree_factors(poly):
    if len(poly)<=1:
        return []
    derivative = [c if j%2 else 0 for j,c in enumerate(poly)][1:]
    if any(derivative):
        repeated = polynomial_gcd(poly,derivative)
        unique = divide(poly,repeated)[0]
        return factor_unique(unique)+squarefree_factors(repeated)
    root = [sqrt(v) for v in poly[::2]]
    found = squarefree_factors(root)
    return found+found


def find_geometry(amplitude):
    points = amplitude["points"]
    scale_values = amplitude["scales"]
    scale = scale_polynomial(points[:105],scale_values[:105])
    if [eval_at(scale,x) for x in points]!=scale_values:
        raise ValueError("The scale interpolation does not pass held-out evaluations")
    lead = scale[-1]
    monic = scaled(scale,gf.pw(lead,-1))
    factors = sorted(squarefree_factors(monic),key=lambda f:(len(f),f))
    if reduce(product,factors,[1])!=monic:
        raise ValueError("Factored scale does not reconstruct the fixed polynomial")
    return dict(scale=scale,rank=len(scale)-1,leading=lead,factors=factors,
                points=len(points),training=105)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("chart",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    result=find_geometry(json.loads(a.chart.read_text(encoding="utf-8")))
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result,flush=True)
