"""Exact rank-42 GF(4096) multiplier, by interpolation over the GF(8) subfield."""

from functools import cache

import kickmix as km


GF = km.GF2Field(12)
PAIRS = ((1, 1), (2, 2), (4, 4), (3, 3), (5, 5), (6, 6))
POLYNOMIAL_WEIGHTS = (0b00111,0b01110,0b11100,0b00010,0b00100,0b01000)


def mul(a,b):
    return int(GF.mul(a,b))


def reduce_xor(values):
    result = 0
    for v in values:
        result ^= v
    return result


def combination(coefficients,basis):
    return reduce_xor(v for i,v in enumerate(basis) if (coefficients>>i)&1)


@cache
def tensor():
    root = GF.primitive_element
    gamma = GF.pow(root,585)
    subfield_basis = (1,gamma,mul(gamma,gamma))
    small = [combination(i,subfield_basis) for i in range(8)]
    indices = {v:i for i,v in enumerate(small)}
    extension = [int(GF.pow(root,i)) for i in range(4)]
    tower = [mul(a,b) for a in extension for b in subfield_basis]
    coords = {combination(i,tower):i for i in range(4096)}
    assert len(coords)==4096

    terms = []
    for point in small[:7]:
        lagrange = 1
        for other in small[:7]:
            if other!=point:
                lagrange = mul(lagrange,mul(root^other,GF.invert(point^other)))
        eval_masks = []
        for bit in range(12):
            polynomial = coords[1<<bit]
            value = 0
            for j in range(3,-1,-1):
                value = mul(value,point)^small[(polynomial>>(3*j))&7]
            eval_masks.append(indices[value])
        powers = [int(GF.pow(gamma,j)) for j in range(5)]
        for (a,b),weight in zip(PAIRS,POLYNOMIAL_WEIGHTS,strict=True):
            left = sum(((a&v).bit_count()&1)<<i for i,v in enumerate(eval_masks))
            right = sum(((b&v).bit_count()&1)<<i for i,v in enumerate(eval_masks))
            terms.append((left,right,mul(lagrange,combination(weight,powers))))
    assert len(terms)==42 and all(a and b and w for a,b,w in terms)
    for i in range(12):
        for j in range(12):
            outcome = reduce_xor(w for a,b,w in terms if a&(1<<i) and b&(1<<j))
            if outcome!=mul(1<<i,1<<j):
                raise AssertionError("The interpolation tensor does not agree with KickMix")
    return tuple(terms)


def append_product(circuit,a,b,out):
    for left,right,image in tensor():
        def wires(word,mask):
            return tuple(w for i,w in enumerate(word) if mask&(1<<i))
        ca,cb,targets = wires(a,left),wires(b,right),wires(out,image)
        setup = [*(("CX",wire,ca[0]) for wire in ca[1:]),
                 *(("CX",wire,cb[0]) for wire in cb[1:]),
                 *(("CX",targets[0],wire) for wire in targets[1:])]
        circuit.gates.extend(setup)
        circuit.gate("CCX",ca[0],cb[0],targets[0])
        circuit.gates.extend(reversed(setup))
