"""Audit the 88-word GF(2) solve and the parallel two-product tail case."""

import argparse
from itertools import combinations
import json
from pathlib import Path


# Captured at start.kmb L23875 by the pinned upstream screen.py.
CARE = 0xcff0fcf0ff0f0ffffff0ffffff0f0f00


def columns():
    r, y, p, s, a, C, D = [sum(1 << word for word in range(128) if CARE >> word & 1 and
                             word >> bit & 1) for bit in range(7)]
    A = a & (CARE ^ p ^ s)
    c, d = C ^ A ^ CARE, D ^ A ^ CARE
    B = (CARE ^ r ^ A) & (CARE ^ s ^ A)
    h = ((r ^ s ^ d) & (c ^ d)) ^ d
    F = (y & (CARE ^ A ^ B ^ h)) ^ (B & h)
    P = c & d
    R = P ^ A
    S = ((P ^ y) & (s ^ c ^ d ^ A)) ^ A
    assert F == ((r & (y ^ R ^ S)) ^ ((R ^ S) & (c ^ d ^ S)))
    assert S == ((y & (s ^ c ^ d)) ^ (R & (p ^ s)) ^ (P & (A ^ p)) ^ (A & (CARE ^ y)))
    return [r, y, p, s, a, c, d, A], F, R, S


def add(basis, value, code):
    while value:
        lead = value.bit_length() - 1
        if lead not in basis:
            basis[lead] = value, code
            return None
        v, m = basis[lead]
        value ^= v
        code ^= m
    return code


def solve(basis, value):
    code = 0
    while value:
        pivot = basis.get(value.bit_length() - 1)
        if pivot is None:
            return None
        v, m = pivot
        value ^= v
        code ^= m
    return code


def modes(null):
    sums = [0]
    for code in null:
        sums += [x ^ code for x in sums]
    return sums


def polar_rank(coefficient, dimension, pairs, shift):
    rows = [0] * dimension
    for k, (i, j) in enumerate(pairs, shift):
        if coefficient >> k & 1:
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    pivots = {}
    for row in rows:
        add(pivots, row, 0)
    return len(pivots)


def fit_known(V, F, R, S):
    W = V[:-1] + [R, S]
    pairs = list(combinations(range(9), 2))
    features = [CARE, *W, *(W[i] & W[j] for i, j in pairs)]
    basis, null = {}, []
    for k, column in enumerate(features):
        relation = add(basis, column, 1 << k)
        if relation is not None:
            null.append(relation)
    point = solve(basis, F)
    assert point is not None
    completions = {hex(point ^ x): polar_rank(point ^ x, 9, pairs, 10) for x in modes(null)}
    return dict(domain_size=CARE.bit_count(), equations=CARE.bit_count(), columns=len(features),
                rank=len(basis), augmented_rank=len(basis), nullity=len(null),
                solutions=dict(sorted(completions.items())))


def parallel_tail(V, F):
    """Test F = affine + two products of affine forms after a first gate P."""
    forms = [0]
    for wire in V:
        forms += [value ^ wire for value in forms]
    pairs = list(combinations(range(8), 2))
    base, null = {}, []
    columns = [CARE, *V, *(V[i] & V[j] for i, j in pairs)]
    for k, column in enumerate(columns):
        relation = add(base, column, 1 << k)
        if relation is not None:
            null.append(relation)
    pairs = pairs + [(i, 8) for i in range(8)]
    checked = fit = completions = 0
    min_rank = None
    valid = []
    for a, b in combinations(range(1, 256), 2):
        if a ^ b < b:
            continue
        checked += 1
        P = forms[a] & forms[b]
        basis, kernel = base.copy(), null.copy()
        for i, value in enumerate([P, *(q & P for q in V)], len(columns)):
            c = add(basis, value, 1 << i)
            if c is not None:
                kernel.append(c)
        point = solve(basis, F)
        if point is None:
            continue
        fit += 1
        for code in modes(kernel):
            completions += 1
            full = point ^ code
            # Remove the coefficient of P from the quadratic block. All the
            # cross terms with P follow the quadratic block for the first 8 wires.
            quadratic = (full & ((1 << len(columns)) - 1)) | ((full >> (len(columns)+1)) << len(columns))
            rank = polar_rank(quadratic, 9, pairs, 9)
            min_rank = rank if min_rank is None else min(rank, min_rank)
            if rank <= 4:
                valid.append([a, b, hex(full), rank])
    assert checked == 10795
    return dict(canonical_first_products=checked, with_quadratic_completion=fit,
                quadratic_completions=completions, min_polar_rank=min_rank, rank_at_most_four=valid)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    V, F, R, S = columns()
    A = V[-1]
    original = V[:5] + [V[5] ^ A ^ CARE, V[6] ^ A ^ CARE]
    affine = {}
    for column in [CARE, *original]:
        add(affine, column, 0)
    assert solve(affine, A) is None
    report = dict(known=fit_known(V, F, R, S), A_is_non_affine_on_original_inputs=True,
                  parallel_tail=parallel_tail(V, F))
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
