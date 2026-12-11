"""Recover the fixed CRT moduli from the actual normalizer's locator inputs."""

import json

from normalization_block_inputs import WORK
from polynomial_karatsuba import Basis, parity_sum
from residues import divide


WIDTH = 900


def lift_block(ports, locator):
    input_basis=Basis()
    for row in locator[:420]:
        input_basis.add(row)
    if len(input_basis.vectors)!=420:
        raise ValueError("The locator encoding does not have 35 independent variable words")
    coords = [input_basis.coordinates(x & ((1<<WIDTH)-1)) for x in ports]
    transfer = [sum((row>>i&1)<<j for j,row in enumerate(coords)) for i in range(420)]
    low = Basis()
    for x in transfer[:48]:
        low.add(x)
    if len(low.vectors) != 48:
        raise ValueError("The first four locator words do not span this block")
    r = low.coordinates(transfer[48])
    modulus = [(r >> (12*i)) & 4095 for i in range(4)]+[1]
    for i,x in enumerate(transfer):
        power,bit=divmod(i,12)
        reduced=divide([0]*power+[1<<bit],modulus)[1]
        encoded=sum(value<<(12*j) for j,value in enumerate(reduced))
        if parity_sum(transfer[:48],encoded)!=x:
            raise ValueError(f"CRT reconstruction failed on locator basis bit {i}")
    return modulus, transfer[:48]


def run():
    chart=json.loads((WORK/"normalization-block-inputs.json").read_text(encoding="utf-8"))
    locator=[int(x,16) for x in chart["locator"]]
    output=[]
    for block in chart["sites"]:
        ports=[int(x,16) for x in block["coordinates"]["left"]]
        p,code=lift_block(ports,locator)
        output.append(dict(delta=block["delta"],pos=block["start"],modulus=p,
                           rank=48,checks=420,transfer=[hex(x) for x in code]))
        print(block["delta"],p,flush=True)
    result=dict(start=chart["start"],sha256=chart["sha256"],sites=output)
    (WORK/"normalization-crt.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    run()
