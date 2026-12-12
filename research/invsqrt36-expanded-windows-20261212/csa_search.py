"""Search a five-product replacement of the first two CSA rows on all 256 inputs.

The first two products are the lowest carries of the two original rows.
We allow any affine two-factor product of the eight original inputs as
a third direction, then close the two remaining output directions exactly.
"""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path


N = 256
ONE = (1 << N) - 1
INPUTS = (5, 6, 10, 11, 12, 20, 26, 33)
OUTPUTS = (8, 9, 24)
DATA = tuple(sum((x >> j & 1) << x for x in range(N)) for j in range(8))


def lin(columns, mask):
    ans = 0
    while mask:
        bit = mask & -mask
        ans ^= columns[bit.bit_length() - 1]
        mask ^= bit
    return ans


def extend(rows, value, index):
    while value and value.bit_length() in rows:
        prev, expr = rows[value.bit_length()]
        value ^= prev
        index ^= expr
    if value:
        rows[value.bit_length()] = (value, index)
        return None
    return index


def basis(columns):
    rows, kernel = {}, []
    for index, value in enumerate(columns):
        coefficient = extend(rows, value, 1 << index)
        if coefficient is not None:
            kernel.append(coefficient)
    return rows, kernel


def rem(rows, value):
    residue = 0
    while value:
        degree = value.bit_length()
        if degree in rows:
            value ^= rows[degree][0]
        else:
            bit = 1 << (degree - 1)
            residue ^= bit
            value ^= bit
    return residue


def solve(rows, value):
    ans = 0
    while value:
        degree = value.bit_length()
        if degree not in rows:
            return None
        prior, mask = rows[degree]
        value ^= prior
        ans ^= mask
    return ans


def span(columns):
    result = [0]
    for col in columns:
        result += [r ^ col for r in result]
    return result


def quadratic_rows(columns):
    return basis([a & b for i, a in enumerate(columns) for b in columns[i:]])[0]


def fact(columns, quadratic, value):
    """Return all reduced factor planes for value = L*R + affine."""
    affine, dep = basis(columns)
    assert not dep and columns[0] == ONE
    if rem(quadratic, value):
        return
    residual = rem(affine, value)
    if not residual:
        yield (0, 0, solve(affine, value))
        return
    _, kernel = basis([rem(quadratic, value & col) for col in columns])
    assert kernel[0] == 1
    # A constant shift in either factor is absorbed into the affine term.
    directions = kernel[1:]
    vals = [lin(columns, mask) for mask in directions]
    masks = span(directions)
    control = span(vals)
    for i, a in enumerate(control[1:], 1):
        bsys, free = basis([rem(affine, a & q) for q in vals])
        match = solve(bsys, residual)
        if match is None:
            continue
        for dep in span(free):
            j = match ^ dep
            if i < j < (i ^ j):
                yield (masks[i], masks[j], solve(affine, value ^ (a & control[j])))


def truth():
    a, b, c, d, e, f, g, h = DATA
    P = (a ^ b) & (a ^ c)
    Q = (a ^ d) & (c ^ h)
    r = (a ^ h ^ P) & (b ^ c ^ P)
    u = (a ^ e ^ P ^ r) & (b ^ h ^ P ^ r)
    s = (c ^ e ^ Q) & (d ^ h ^ P ^ Q)
    v = (ONE ^ c ^ f ^ Q ^ s) & (c ^ d ^ e ^ h ^ P ^ r ^ Q ^ s)
    return (P, Q), (ONE ^ e ^ h ^ P ^ Q, c ^ e ^ f ^ h ^ P ^ Q ^ r ^ s,
                     e ^ f ^ g ^ h ^ P ^ Q ^ r ^ s ^ u ^ v)


def candidate_search():
    first, output = truth()
    input_basis = [ONE, *DATA]
    fixed = input_basis + list(first)
    quadratic = quadratic_rows(fixed)
    affine, _ = basis(fixed)
    assert not rem(affine, output[0])
    y = [rem(affine, value) for value in output[1:]]
    assert len(basis(y)[0]) == 2
    counts = Counter()
    found = []
    seen = set()

    forms = span(DATA)
    for i, a in enumerate(forms[1:], 1):
        for j in range(i + 1, 256):
            if j >= (i ^ j):
                continue
            counts["input_factor_planes"] += 1
            v = a & forms[j]
            signature = rem(affine, v)
            if not signature or signature in seen:
                continue
            seen.add(signature)
            columns = fixed + [v]
            D1, _ = basis(columns)
            axes = [rem(D1, z) for z in y]
            if len(basis(axes)[0]) != 2:
                counts["dependent_on_output"] += 1
                continue
            targets = span(axes)
            local_quadratic = quadratic.copy()
            for k, z in enumerate(columns):
                extend(local_quadratic, z & v, 1 << k)
            for d in (1, 2, 3):
                f = targets[d]
                if rem(local_quadratic, f):
                    continue
                counts["quadratic_first_consistent"] += 1
                first_gate = next(fact(columns, local_quadratic, f), None)
                if first_gate is None:
                    continue
                counts["first_factored"] += 1
                next_columns = columns + [f]
                end = targets[2 if d == 1 else 1]
                second_gate = next(fact(next_columns, quadratic_rows(next_columns), end), None)
                if second_gate is not None:
                    counts["five_product_solutions"] += 1
                    found.append((i << 1, j << 1, d, list(first_gate), list(second_gate)))
                    if len(found) == 1:
                        print("first witness", found[0], flush=True)
    return {"counts": dict(counts), "solutions": found}



def anf(value):
    """Transform the truth word to algebraic-normal-form coefficients."""
    for j in range(8):
        stride = 1 << j
        target = sum(((1 << stride) - 1) << offset for offset in range(stride,N,2*stride))
        value ^= (value << stride) & target
    return value


def degrees(value):
    packed=anf(value)
    return max(i.bit_count() for i in range(N) if packed >> i & 1)


def lower_bound():
    """Rule out four products with arbitrary affine factors on all eight inputs."""
    base = [ONE, *DATA]
    _, outputs = truth()
    assert tuple(map(degrees,outputs)) == (2,4,5)
    polynomial=anf(outputs[0])
    matrix=[0]*8
    for i,j in combinations(range(8),2):
        if polynomial >> ((1<<i) | (1<<j)) & 1:
            matrix[i] ^= 1<<j
            matrix[j] ^= 1<<i
    rank=len(basis(matrix)[0])
    assert rank==4
    assert not list(fact(base,quadratic_rows(base),outputs[0]))
    # Any four-product circuit must reach three independent output directions.
    # Its first product is quadratic and cannot be in their span modulo affine
    # functions. Once that one hidden direction is used, each further product
    # must add one of the three output directions. Its degree forces their order.
    assert len(basis([*base,*outputs])[0]) == len(base)+3
    counts,found = Counter(), []
    linear = span(DATA)
    initial_quad = quadratic_rows(base)
    for i,a in enumerate(linear[1:],1):
        for j in range(i+1,256):
            if j >= (i ^ j):
                continue
            counts["first_factor_planes"] += 1
            hidden = a & linear[j]
            cols = [*base,hidden]
            initial = initial_quad.copy()
            for k,v in enumerate(cols):
                extend(initial,hidden&v,1<<k)
            first = next(fact(cols,initial,outputs[0]),None)
            if first is None:
                continue
            counts["can_generate_lower"] += 1
            cols.append(outputs[0])
            second = next(fact(cols,quadratic_rows(cols),outputs[1]),None)
            if second is None:
                continue
            counts["can_generate_middle"] += 1
            cols.append(outputs[1])
            last = next(fact(cols,quadratic_rows(cols),outputs[2]),None)
            if last is not None:
                counts["can_finish"] += 1
                found.append((i<<1,j<<1,first,second,last))
    return {"inputs": N, "output_degrees": [2,4,5], "counts": counts,
            "lower_output_polar_rank":rank, "four_product_solutions":found}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", required=True, type=Path)
    cli.add_argument("--lower-bound",action="store_true")
    args = cli.parse_args()
    report = lower_bound() if args.lower_bound else candidate_search()
    args.receipt.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(report["counts"], flush=True)


if __name__ == "__main__":
    main()
