"""Check the coefficient-formation instructions of the actual measured KMB delta."""

import argparse
import json
from pathlib import Path
import struct
from zipfile import ZipFile

from integrate_polynomial_karatsuba import PROJECT, measure_module
from compose_signed_delta import sections
from emit_normalization_right import WIDTH, coefficient_forms, emit_affine, pure_affine
from normalization_block_inputs import WORK


def run(delta,out):
    measure_module(PROJECT)
    from replay659 import Ops, small

    geometry=json.loads((WORK/'parity-karatsuba-coordinates.json').read_text(encoding='utf-8'))
    certificate=json.loads((WORK/'normalization-block-inputs.json').read_text(encoding='utf-8'))
    coefficients=coefficient_forms(geometry)
    for q in certificate['clean_at_start']:
        if any(row>>q&1 for row in coefficients):
            raise ValueError('A right coefficient reads a zero work wire')
    with ZipFile(delta) as archive:
        manifest=json.loads(archive.read('manifest.json'))
        right=manifest['right_polynomials']
        emit=Ops()
        expected=[1<<q for q in range(WIDTH)]
        for q,row in zip(right['right_wires'],coefficients,strict=True):
            expected[q]=row
        emit_affine(emit,expected)
        standalone=small('expected physical prefix',emit,False)
        actual=[]
        for tag in range(1,10):
            try:
                _,_,part=next(sections(archive,tag))
            except StopIteration:
                part=b''
            if standalone.sizes[tag-1] and not part.startswith(bytes(standalone.planes[tag-1])):
                raise ValueError(f'KMB plane {tag} does not begin with right coefficient formation')
            size=standalone.sizes[tag-1]
            actual.append(part[:size])
    columns=[(iter(struct.unpack('<'+'I'*(len(block)//4),block)) if block else iter(()))
             for block in actual[1:]]
    shapes={17:(5,),33:(3,4),34:(3,4)}
    entries=[]
    for op in actual[0]:
        args=[next(columns[i]) for i in shapes[op]]
        entries.append((op,*(args+[0])[:2]))
    frame,_,resets=pure_affine(entries,[])
    if frame!=expected or resets:
        raise ValueError('The actual gate rows fail the full affine coefficient check')
    report=dict(sha256=manifest['sha256'],parent_sha256=manifest['parent_sha256'],
                gates=len(entries),right_words=34,matched_affine_output_bits=408,
                checked_input_bits=900,paid=0)
    out.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('delta',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    run(args.delta,args.out)
