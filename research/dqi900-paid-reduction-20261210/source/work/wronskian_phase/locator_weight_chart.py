"""Identify the physical Chien amplitude chart by exact binary interpolation."""

import argparse
import json
from pathlib import Path

from polynomial_karatsuba import Basis, bits, dual_vectors, parity_sum
from residues import gf
from full_residue_phase import transpose
from integrate_polynomial_karatsuba import ROOT


def dot_field_rows(columns, rows):
    return [parity_sum(rows, line) for line in transpose(columns)]


def field_columns(c):
    return [gf.m(c,1<<i) for i in range(12)]


def lagrange_denominators(points):
    result = []
    for r in points:
        v = 1
        for z in points:
            if r!=z:
                v = gf.m(v,r^z)
        result.append(gf.pw(v,-1))
    return result


def lagrange_weights(points,inv_denominators,x):
    product = 1
    for r in points:
        product = gf.m(product,r^x)
    return [gf.m(product,gf.m(inverse,gf.pw(r^x,-1)))
            for r,inverse in zip(points,inv_denominators,strict=True)]


def coefficients(basis, point_rows, points, size):
    """Exact Lagrange interpolation from evaluation forms over GF(4096)."""
    from residues import product, scaled
    polynomials = []
    for i, x in enumerate(points):
        a,v = [1],1
        for y in points:
            if x!=y:
                a = product(a,[y,1])
                v = gf.m(v,x^y)
        polynomials.append(scaled(a,gf.pw(v,-1)))
    output = [[0]*12 for _ in range(size)]
    for evaluation,weights in zip(point_rows,polynomials,strict=True):
        for i,c in enumerate(weights):
            for j,x in enumerate(dot_field_rows(field_columns(c),evaluation)):
                output[i][j] ^= x
    if sum(len(word) for word in output)!=12*size or len(basis.vectors)!=12*size:
        raise ValueError("Unexpected interpolation rank")
    return output


def actual_scale(points,rows):
    basis = Basis()
    for block in rows[:35]:
        for row in block:
            basis.add(row)
    if len(basis.vectors)!=420:
        raise ValueError("The first 35 amplitude words are not independent")
    inv = lagrange_denominators(points[:35])
    for i,(x,result) in enumerate(zip(points[35:],rows[35:],strict=True)):
        cols = [basis.coordinates(w) for w in result]
        constituents = [transpose(tuple((col >> (12*j))&4095 for col in cols)) for j in range(35)]
        scalar = [values[0] for values in constituents]
        if any(list(v)!=field_columns(z) for v,z in zip(constituents,scalar,strict=True)):
            raise ValueError(f"Point {i+35} is not in the GF(4096)-linear amplitude chart")
        l = lagrange_weights(points[:35],inv,x)
        outside_scale = gf.m(l[0],gf.pw(scalar[0],-1))
        current_scale = [gf.m(outside_scale,gf.m(z,gf.pw(w,-1))) for z,w in zip(scalar,l,strict=True)]
        if i == 0:
            frame = current_scale
            available = list(frame)
        elif current_scale != frame:
            raise ValueError(f"Point {i+35} has inconsistent interpolating scales")
        available.append(outside_scale)
    return basis,available


def map_amplitude(physical,bases):
    sites = physical["sites"]
    points = [gf.E[b["position"]] for b in bases[:len(sites)]]
    rows = []
    for site,cal in zip(sites,bases,strict=False):
        form = [int(v,16) for v in site["payload_forms"]]
        inverse = dual_vectors(transpose(cal["basis_columns"]))
        rows.append(dot_field_rows(inverse,form))
    basis,c = actual_scale(points,rows)
    scaled_rows = [dot_field_rows(field_columns(s),r) for s,r in zip(c,rows,strict=True)]
    out = coefficients(basis,scaled_rows[:35],points[:35],35)
    for x,expected in zip(points,scaled_rows,strict=True):
        checked = [0]*12
        scale = 1
        for word in out:
            checked = [r^s for r,s in zip(checked,dot_field_rows(field_columns(scale),word),strict=True)]
            scale = gf.m(scale,x)
        if checked != expected:
            raise ValueError("The coefficient chart failed a physical holdout")
    support = sorted({i for word in out for row in word for i in bits(row)})
    return dict(point_count=len(points),rank=len(basis.vectors),points=points,scales=c,wires=support,
                coefficients=[[hex(row) for row in word] for word in out])


def compose(*maps):
    result = tuple(1<<j for j in range(12))
    for columns in reversed(maps):
        result = tuple(parity_sum(columns,x) for x in result)
    return result


def inverse(columns):
    return dual_vectors(transpose(columns))


def locator_frames(points,forms):
    # The characteristic polynomial of a cross ratio recovers the binary
    # field frame without probing the locator's unknown values.
    affine = 1<<900
    data = [[word & (affine-1) for word in row] for row in forms]
    base = Basis()
    for row in data[:35]:
        for word in row:
            base.add(word)
    if len(base.vectors)!=420:
        raise ValueError("The locator code has unexpected rank")

    def blocks(words):
        rows = [base.coordinates(w) for w in words]
        return [transpose(tuple((col >> (12*j))&4095 for col in rows)) for j in range(35)]

    coords = [blocks(row) for row in data[35:]]
    inv_denominators = lagrange_denominators(points[:35])
    lag = [lagrange_weights(points[:35],inv_denominators,p) for p in points[35:]]
    first,second = coords[:2]
    l0,l1 = lag[:2]
    for j in range(1,35):
        ratio = gf.m(gf.m(l0[j],gf.pw(l1[j],-1)),gf.m(l1[0],gf.pw(l0[0],-1)))
        algebra = Basis()
        powers = [gf.pw(ratio,n) for n in range(12)]
        for power in powers:
            algebra.add(power)
        if len(algebra.vectors)==12:
            break
    else:
        raise ValueError("No generating field element in the cross ratios")
    action = compose(first[j],inverse(second[j]),second[0],inverse(first[0]))
    image = [1]
    for _ in range(11):
        image.append(parity_sum(action,image[-1]))
    if len({parity_sum(image,algebra.coordinates(w)) for w in range(4096)}) != 4096:
        raise ValueError("The locator field chart is singular")
    first_frame = tuple(parity_sum(image,algebra.coordinates(1<<i)) for i in range(12))
    anchor_frames = [
        inverse(compose(field_columns(gf.pw(l,-1)), inverse(first_frame), block))
        for l,block in zip(l0,first,strict=True)
    ]
    other_frames = [
        compose(block[0],anchor_frames[0],field_columns(gf.pw(l[0],-1)))
        for block,l in zip(coords,lag,strict=True)
    ]
    for i,(native,l,new) in enumerate(zip(coords,lag,other_frames,strict=True)):
        for j,(b,r,old) in enumerate(zip(native,l,anchor_frames,strict=True)):
            if compose(new,field_columns(r),inverse(old)) != b:
                raise ValueError(f"Locator cross-ratio holdout mismatch at point {i+35}, block {j}")
    return base,[*anchor_frames,*other_frames],lag


def map_locator(physical,bases):
    sites = physical["sites"]
    points = [gf.E[b["position"]] for b in bases[:len(sites)]]
    forms = [[int(w,16) for w in site["locator_forms"]] for site in sites]
    base,frames,lag = locator_frames(points,forms)
    a = 1<<900
    decoded = [dot_field_rows(inverse(frame),value) for frame,value in zip(frames,forms,strict=True)]
    offsets = [sum((v>>900&1)<<j for j,v in enumerate(word)) for word in decoded]
    residual = []
    constant_shape = []
    for x,o,weights in zip(points[35:],offsets[35:],lag,strict=True):
        c = gf.pw(x,-1)
        for j,w in enumerate(weights):
            o ^= gf.m(w,offsets[j])
            c ^= gf.m(w,gf.pw(points[j],-1))
        residual.append(o)
        constant_shape.append(c)
    leading = []
    for x in points[35:]:
        value = 1
        for y in points[:35]:
            value=gf.m(value,x^y)
        leading.append(value)
    if all(r==0 for r in residual):
        raise ValueError("Expected the nonzero fixed projective coordinate in the physical locator")
    for kind,shape in (("fixed-constant",constant_shape),("fixed-leading",leading)):
        scale = gf.m(residual[0],gf.pw(shape[0],-1))
        if [gf.m(scale,v) for v in shape]==residual:
            break
    else:
        raise ValueError("The locator offsets disagree with both physical polynomial shapes")
    anchor = decoded[:35]
    if kind=="fixed-leading":
        adjust = [gf.m(scale,gf.pw(x,35)) for x in points[:35]]
    else:
        adjust = [gf.m(scale,gf.pw(x,-1)) for x in points[:35]]
    linear = [[word ^ (a if c>>j & 1 else 0) for j,word in enumerate(row)]
              for row,c in zip(anchor,adjust,strict=True)]
    derived = coefficients(base,linear,points[:35],35)
    fixed_word = [a if scale>>j & 1 else 0 for j in range(12)]
    full = [fixed_word,*derived] if kind=="fixed-constant" else [*derived,fixed_word]
    for x,e in zip(points,decoded,strict=True):
        check = [0]*12
        for row in reversed(full):
            check = [v^w for v,w in zip(dot_field_rows(field_columns(x),check),row,strict=True)]
        if kind=="fixed-constant":
            check = dot_field_rows(field_columns(gf.pw(x,-1)),check)
        if check != e:
            raise ValueError("The physical locator coefficient holdout did not reconstruct")
    return dict(shape=kind,normalized_fixed_coefficient=scale,rank=len(base.vectors),
                constant_or_leading=scale,coefficients=[[hex(x) for x in w] for w in full],
                wires=sorted({i for row in full for v in row for i in bits(v & (a-1))}))


def run(physical,output):
    b=ROOT/"work/wronskian_phase/full-residue/residue-bases.json"
    data=json.loads(physical.read_text(encoding="utf-8"))
    bases=json.loads(b.read_text(encoding="utf-8"))["cells"]
    result=map_amplitude(data,bases)
    result["locator"]=map_locator(data,bases)
    if set(result["wires"]) & set(result["locator"]["wires"]):
        raise ValueError("The physical locator and amplitude coefficient codes overlap")
    output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print("Physical amplitude polynomial",result["rank"],"rank,",len(result["wires"]),"wires,",
          result["point_count"],"interpolation points, locator",result["locator"]["shape"],
          len(result["locator"]["wires"]),"separate wires",flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("physical",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    run(a.physical,a.output)
