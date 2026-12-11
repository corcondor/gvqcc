"""Put the two 17-coefficient right polynomials on the live 900Q work bank."""

import json

from normalization_block_inputs import WORK
from polynomial_karatsuba import Basis, bits, dual_vectors, parity_sum
from residues import divide


WIDTH=900
AFFINE=1<<WIDTH
FIELD=12
DEGREE=17


def half_residues(cells):
    results=[[],[]]
    for cell in cells:
        width=(len(cell['q'])-1)*FIELD
        decoded=[int(v,16) for v in cell['input_decode']]
        raw=[int(v,16) for v in cell['physical_right_forms']]
        image=[parity_sum(raw,sum((col>>j&1)<<i for i,col in enumerate(decoded)))
               for j in range(2*width)]
        for i,plane in enumerate(results):
            plane.extend(image[i*width:(i+1)*width])
    return results


def binary_crt(cells):
    # Seven quadratics in U=X^2, two coefficients at infinity, one at zero.
    dimension=DEGREE*FIELD
    eval_columns=[]
    for i in range(dimension):
        degree,bit=divmod(i,FIELD)
        poly=[0]*degree+[1<<bit]
        s=[]
        for cell_number,cell in enumerate(cells):
            if cell_number==7:
                s.extend([1<<bit if degree==j else 0 for j in (16,15)])
            else:
                small=divide(poly,cell['q'])[1]
                s.extend((small+[0]*2)[:len(cell['q'])-1])
        if len(s)!=DEGREE:
            raise ValueError('The polynomial encoding did not fill its 17 coefficients')
        eval_columns.append(sum(v<<(FIELD*j) for j,v in enumerate(s)))
    basis=Basis()
    for column in eval_columns:
        basis.add(column)
    if len(basis.vectors)!=dimension:
        raise ValueError('The finite and infinity residues do not determine the right coefficients')
    columns=[basis.coordinates(1<<i) for i in range(dimension)]
    return [sum((col>>j&1)<<i for i,col in enumerate(columns)) for j in range(dimension)]


def coefficient_forms(geometry):
    right=half_residues(geometry['cells'])
    interpolate=binary_crt(geometry['cells'])
    output=[parity_sum(r,form) for r in right for form in interpolate]
    basis=Basis()
    for row in output:
        basis.add(row&(AFFINE-1))
    if len(basis.vectors)!=408:
        raise ValueError('The phase circuit cannot create both independent right polynomials')
    return output


def pure_affine(rows,clean):
    frame=[1<<q for q in range(WIDTH)]
    live=AFFINE-1
    for q in clean:
        live^=1<<q
    resets=0
    for op,a,b,*_ in rows:
        if op==17:
            frame[a]^=AFFINE
        elif op==33:
            frame[b]^=frame[a]
        elif op==34:
            frame[a],frame[b]=frame[b],frame[a]
        elif op==18:
            if frame[a]&(live|AFFINE):
                raise ValueError('A reset in the initial normalization border erases live data')
            resets+=1
        else:
            raise ValueError(f'Expected initial affine preparation, found {op}')
    return frame,live,resets


def invert_affine(rows):
    inv=dual_vectors([r&(AFFINE-1) for r in rows])
    before=sum((r>>WIDTH)<<i for i,r in enumerate(rows))
    inverse=[]
    for j in range(WIDTH):
        row=sum((q>>j&1)<<i for i,q in enumerate(inv))
        inverse.append(row|(((row&before).bit_count()&1)<<WIDTH))
    return inverse


def compose(forms,source):
    return [parity_sum(source,f&(AFFINE-1))^(f&AFFINE) for f in forms]


def emit_affine(emit,rows):
    layout=[r&(AFFINE-1) for r in rows]
    ops=[]
    for j in range(WIDTH):
        if not layout[j]>>j&1:
            pivot=next(i for i in range(j,WIDTH) if layout[i]>>j&1)
            if pivot!=j:
                layout[j],layout[pivot]=layout[pivot],layout[j]
                ops.append((34,j,pivot))
        for i,row in enumerate(layout):
            if i!=j and row>>j&1:
                layout[i]^=layout[j]
                ops.append((33,j,i))
    if any(r!=1<<j for j,r in enumerate(layout)):
        raise ValueError('The coefficient-frame transformation is singular')
    for opcode,a,b in reversed(ops):
        emit.op(opcode,a,b)
    for q,r in enumerate(rows):
        if r&AFFINE:
            emit.op(17,q)


def prefix_piece(rows):
    from replay659 import Ops, small

    geometry=json.loads((WORK/'parity-karatsuba-coordinates.json').read_text(encoding='utf-8'))
    physical=json.loads((WORK/'normalization-block-inputs.json').read_text(encoding='utf-8'))
    new_right=coefficient_forms(geometry)
    support=sorted({i for row in new_right for i in bits(row&(AFFINE-1))})
    if len(support)!=408:
        raise ValueError(f'The right register occupies {len(support)} physical wires')
    lhs={i for row in physical['locator'][:420] for i in bits(int(row,16))}
    if lhs.intersection(support):
        raise ValueError('The physical operands overlap')
    prefix,live,resets=pure_affine(rows,physical['clean_at_start'])
    frame=[1<<q for q in range(WIDTH)]
    for wire,form in zip(support,new_right,strict=True):
        frame[wire]=form
    next_preparation=compose(prefix,invert_affine(frame))
    if compose(next_preparation,frame)!=prefix:
        raise ValueError('The reconstructed preparation differs from the original')
    prepared=Ops()
    emit_affine(prepared,frame)
    emit_affine(prepared,next_preparation)
    if resets:
        clean=next(i for i,r in enumerate(prefix) if not (r&(live|AFFINE)))
        for _ in range(resets):
            prepared.op(18,clean)
    ready=small('right coefficient formation and residue routing',prepared,False)
    return ready,dict(right_wires=support,left_words=35,right_words=34,
                      workspace=len(physical['clean_at_start']),old_instructions=len(rows),
                      new_instructions=ready.sizes[0],new_paid=0,retained_resets=resets)
