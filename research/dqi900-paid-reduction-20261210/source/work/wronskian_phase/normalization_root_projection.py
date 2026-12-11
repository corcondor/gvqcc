"""Test whether phase-only evaluation makes the old amplitude linear in its right input."""

import argparse
import json
from pathlib import Path

from locator_weight_chart import field_columns
from normalization_product_model import CONSTANT, MASK, SIZE, choose_coordinates, load, sides
from polynomial_karatsuba import Basis, bits
from residues import TRACE, gf


def evaluation_rows(a):
    rows=[0]*12
    x=1
    for i in range(35):
        for j,w in enumerate(field_columns(x)):
            for out in bits(w):
                rows[out] |= 1<<(12*i+j)
        x=gf.m(x,a)
    return rows


def run(out):
    policy=load('normalization-block-inputs.json')
    symbol=load('full-normalization-symbols.json')
    chart=load('paired-physical-chart.json')
    inputs,_,_,_=choose_coordinates(symbol['output']['D'],policy,chart)
    live=(CONSTANT-1)^sum(1<<w for w in policy['clean_at_start'])
    _,bilinear=sides(symbol['terms'],symbol['output']['K'])
    terms=[]
    for t,v in bilinear:
        a,b=(inputs.coordinates(t[key]&live) for key in ('left','right'))
        if a>>SIZE:a,b=b,a
        if a>>SIZE or (b&MASK):
            raise ValueError('An old product mixed its operand banks')
        terms.append((a,b>>SIZE,v))
    result=[]
    for point in chart['points'][:12]:
        lines=evaluation_rows(point)
        relation=Basis()
        for row in lines:
            relation.add(row)
        trace=0
        for i,row in enumerate(lines):
            if TRACE[1<<i]:
                trace ^= row
        restricted=[0]*SIZE
        for a,b,w in terms:
            if (w&trace).bit_count()&1:
                tail,_=relation.reduce(a)
                for index in bits(b):
                    restricted[index] ^= tail
        residue=Basis()
        for slice in restricted:
            residue.add(slice)
        result.append(dict(point=point,root_constraints=len(relation.vectors),
                           residual_locator_dependence_rank=len(residue.vectors)))
    payload=dict(sha256=policy['sha256'],map='Tr(K(a)) restricted to D(a)=0 with symbolic right bits',points=result)
    out.write_text(json.dumps(payload,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(payload),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    run(parser.parse_args().out)
