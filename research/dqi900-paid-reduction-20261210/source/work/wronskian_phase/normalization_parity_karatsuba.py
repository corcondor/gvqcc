"""Find and certify the shared even/odd Karatsuba coordinates of the real normalization."""

import argparse
import json
from pathlib import Path

from normalization_product_model import CONSTANT, MASK, SIZE, choose_coordinates, load, sides
from polynomial_karatsuba import Basis, bits, dual_vectors, parity_sum
from residues import gf


WORD = 12
DEGREE = 35


def columns_of_tensor(terms, a, right_width):
    rows=[0]*right_width
    for left,right,w in terms:
        if (left&a).bit_count()&1:
            for i in bits(right):
                rows[i]^=w
    return tuple(rows)


def make_basis(vectors):
    b=Basis()
    for v in vectors:
        b.add(v)
    return b


def term_banks():
    physical=load('normalization-block-inputs.json')
    symbol=load('full-normalization-symbols.json')
    chart=load('paired-physical-chart.json')
    windows=load('full-normalization-trace.json')['bilinear_effects']
    source,dual,origin,_=choose_coordinates(symbol['output']['D'],physical,chart)
    live=(CONSTANT-1)^sum(1<<q for q in physical['clean_at_start'])
    affine,terms=sides(symbol['terms'],symbol['output']['K'])
    cells=[[] for _ in windows]
    for item,target in terms:
        a,b=(source.coordinates(item[k]&live) for k in ('left','right'))
        if a>>SIZE:
            a,b=b,a
        if a>>SIZE or b&MASK:
            raise ValueError('The left/right form is not separated')
        slot=next(j for j,r in enumerate(windows) if r['start']<=item['pc']<=r['end'])
        cells[slot].append((a,b>>SIZE,target))
    bases=[make_basis(b for _,b,_ in frame) for frame in cells]
    together=make_basis(b for basis in bases for b in basis.vectors)
    for i in range(SIZE):
        together.add(1<<i)
    unit_vectors=dual_vectors(together.vectors)
    out=[]
    offset=0
    for frame, coordinates in zip(cells,bases,strict=True):
        local=tuple((a,coordinates.coordinates(b),w) for a,b,w in frame)
        end=offset+len(coordinates.vectors)
        q_dual=[parity_sum(dual[SIZE:],v) for v in unit_vectors[offset:end]]
        raw=[parity_sum(source.vectors[SIZE:],v) for v in coordinates.vectors]
        rows=[r | ((r&origin).bit_count()&1)<<900 for r in raw]
        d_monic=[]
        for v in q_dual:
            value=parity_sum(affine,v)
            for term,output in terms:
                a,b=term['left'],term['right']
                ah,bh=(a&origin).bit_count()&1,(b&origin).bit_count()&1
                da,db=(a&v).bit_count()&1,(b&v).bit_count()&1
                if ((ah^da)&(bh^db))^(ah&bh):
                    value^=output
            d_monic.append(value)
        out.append((local,coordinates,rows,tuple(d_monic)))
        offset=end
    return out


def make_matrices(terms, right_width):
    matrices={}

    def matrix(j):
        if j not in matrices:
            matrices[j]=columns_of_tensor(terms,1<<j,right_width)
        return matrices[j]

    return matrix


def act(columns,x):
    return parity_sum(columns,x)


def even_odd_coordinates(terms, width, modulus, slot, monic):
    matrix=make_matrices(terms,width)
    zero=(0,)*width
    if slot==7:
        even,odd=matrix(34*WORD),monic
        scalar_offset=34*WORD
        shift=matrix(32*WORD)
    else:
        even,odd=matrix(0),matrix(WORD)
        scalar_offset=0
        shift=matrix(2*WORD) if slot!=8 else zero
    output_basis=make_basis(even)
    if len(output_basis.vectors)!=width:
        raise ValueError('The constant-coefficient slice is singular')
    scalar=[tuple(output_basis.coordinates(c) for c in matrix(scalar_offset+i)) for i in range(WORD)]
    x2=tuple(output_basis.coordinates(c) for c in shift)
    identity=tuple(1<<i for i in range(width))
    if scalar[0]!=identity:
        raise ValueError('Scalar one is not the identity')

    def scale(a,v):
        return parity_sum([act(s,v) for s in scalar],a)

    def multiply_quadratic(a,v):
        return scale(a&4095,v)^act(x2,scale(a>>12,v))

    for i in range(WORD):
        for j in range(WORD):
            for v in identity:
                action=act(scalar[i],act(scalar[j],v))
                if action!=scale(gf.m(1<<i,1<<j),v):
                    raise ValueError('The right field action disagrees with the physical locator')
        for v in identity:
            if act(x2,act(scalar[i],v))!=act(scalar[i],act(x2,v)):
                raise ValueError('The even-power action does not commute with the field')
    for v in identity:
        value=0
        for f in reversed(modulus):
            value=act(x2,value)^scale(f,v)
        if value:
            raise ValueError('The even-power action does not satisfy the actual quadratic modulus')

    extension_width=(len(modulus)-1)*WORD
    def coordinate_line(v):
        return tuple(multiply_quadratic(1<<i,v) for i in range(extension_width))

    if slot==7:
        odd_shift=matrix(33*WORD)
        image=tuple(act(even,act(x2,v)) for v in identity)
        hull=Basis()
        preimage=[]
        for v,u in zip(identity,image,strict=True):
            count=len(hull.vectors)
            hull.add(u)
            if count<len(hull.vectors):preimage.append(v)
        links=Basis()
        independent=[]
        for v in identity:
            constraints=0
            for j in range(WORD):
                outside,_=hull.reduce(act(odd_shift,scale(1<<j,v)))
                constraints|=outside<<(SIZE*j)
            difference,mix=links.reduce(constraints)
            if difference:
                links.add(constraints)
                independent.append(v)
                continue
            a=v^parity_sum(independent,mix)
            b=parity_sum(preimage,hull.coordinates(act(odd_shift,a)))
            left,right=coordinate_line(a),coordinate_line(b)
            frame=make_basis((*left,*right))
            if len(frame.vectors)!=width:
                continue
            # d35 is the fixed monic term. The part of its map outside this
            # prolongation is a single linear correction to the result.
            odd_targets=tuple([*(act(even,v) for v in right[:WORD]),
                               *(act(odd_shift,v) for v in left[:WORD]),
                               *(act(monic,v) for v in right[:WORD]),
                               *(act(odd_shift,v) for v in right[:WORD])])
            odd=tuple(act(odd_targets,frame.coordinates(v)) for v in identity)
            if any(act(odd,act(x2,v))!=act(odd_shift,v) for v in identity):
                raise ValueError('The high-window extension disagrees with the shifted odd term')
            break
        else:
            raise ValueError('The two leading jets cannot share a high-window cross term')

    links=Basis()
    leading=[]
    nullspace=[]
    for v in identity:
        column=0
        for i in range(extension_width):
            hold=act(odd,multiply_quadratic(1<<i,v))
            difference,_=output_basis.reduce(hold)
            if difference:
                column|=difference<<(SIZE*i)
        residue,combination=links.reduce(column)
        if residue:
            links.add(column)
            leading.append(v)
        else:
            nullspace.append(v^parity_sum(leading,combination))
    matched=None
    for v in nullspace:
        line=coordinate_line(v)
        compatible=output_basis.coordinates(act(odd,v))
        alternate=coordinate_line(compatible)
        if len(make_basis((*line,*alternate)).vectors)==width and all(
                act(odd,a)==act(even,b) for a,b in zip(line,alternate,strict=True)):
            matched=line,alternate
            break
    if matched is None:
        raise ValueError('No compatible Karatsuba split in these active basis vectors')
    left,right=matched
    low=tuple(act(even,c) for c in left)
    diagonal=tuple(act(odd,c) for c in left)
    top=tuple(act(odd,c) for c in right)
    powers=(identity,x2)
    p=list(powers)
    while len(p)<(DEGREE+1)//2:
        p.append(tuple(act(x2,v) for v in p[-1]))
    for i in range(DEGREE):
        if slot==7:
            image,steps=(even,(34-i)//2) if not i&1 else (odd,(35-i)//2)
        else:
            image,steps=(even if not i&1 else odd),i//2
        for j in range(WORD):
            check=tuple(act(image,act(p[steps],act(scalar[j],v))) for v in identity)
            if check!=matrix(i*WORD+j):
                raise ValueError(f'Missing coefficient dependence {i},{j}')
    coordinate=make_basis((*left,*right))
    right_decode=[coordinate.coordinates(v) for v in identity]
    return dict(q=modulus,active_basis_checks=DEGREE*WORD*width,scalar_action_checks=WORD*WORD*width,
                input_decode=[hex(v) for v in right_decode],
                output_low=[hex(v^w) for v,w in zip(low,diagonal,strict=True)],
                output_middle=[hex(v) for v in diagonal],
                output_high=[hex(v^w) for v,w in zip(top,diagonal,strict=True)],
                extra_monic_linear=([hex(v^w) for v,w in zip(odd,monic,strict=True)] if slot==7 else None))


def run(out):
    crt=load('normalization-crt.json')
    saved=[]
    moduli=[row['modulus'][::2] for row in crt['sites']]+[[0,0,1],[0,1]]
    for i,((terms,right,raw,monic),mod) in enumerate(zip(term_banks(),moduli,strict=True)):
        try:
            result=even_odd_coordinates(terms,len(right.vectors),mod,i,monic)
        except ValueError as error:
            result=dict(q=mod,error=str(error))
        result['physical_right_forms']=[hex(v) for v in raw]
        saved.append(result)
        print('Finite-field place',i,mod,result.get('error','certified'),flush=True)
    out.write_text(json.dumps(dict(sha256=crt['sha256'],cells=saved),indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    run(parser.parse_args().out)
