"""Check the joint outputs of two adjoining CCX gates when their boundary inputs vary."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from check_equations import add, solve
from route import EMPTY, WIDTH, advance, find, sym


FIRST = 15762
END = 15773
PORTS = (7, 14, 15, 11, 8, 9, 30)
TARGETS = (15, 30)


def bits(value):
    count = (sym.N + 7) // 8
    return np.unpackbits(np.frombuffer(value.to_bytes(count, "little"), dtype=np.uint8),
                         count=sym.N, bitorder="little")


def constant_per_word(keys, flags, total, size):
    ones = np.bincount(keys[flags != 0], minlength=size)
    return bool(np.all((ones == 0) | (ones == total)))


def quadratic_span(entry, changed, routes, product):
    """A 2-AND joint circuit of rank 2 must introduce a quadratic output direction first."""
    old = [q.get(EMPTY, 0) for q in entry]
    f, g = (old[i] ^ changed[i].get(EMPTY, 0) for i in TARGETS)
    p = product[EMPTY]
    feasible, one_direction = [], []
    for mask in sorted(routes):
        live = [q ^ (p if mask >> i & 1 else 0) for i, q in enumerate(old)]
        affine, quad = {}, {}
        for value in [sym.ALL, *live]:
            add(affine, value, 0)
        quad.update(affine)
        for a, b in combinations(live, 2):
            add(quad, a & b, 0)
        has_two_outputs = []
        for x in (0, 1):
            A = f ^ (p if x else 0)
            for y in (0, 1):
                B = g ^ (p if y else 0)
                choices = [A, B, A ^ B]
                if any(solve(affine, v) is not None for v in choices):
                    one_direction.append((mask, x, y))
                    continue
                fitting = [k for k, v in enumerate(choices) if solve(quad, v) is not None]
                if fitting:
                    has_two_outputs.append((x, y, fitting))
        if has_two_outputs:
            feasible.append((mask, has_two_outputs))
    return dict(cases=4*len(routes), relaxed_input_wires=WIDTH,
                cases_with_at_most_one_nonlinear_output_direction=one_direction,
                rank_two_cases_with_a_quadratic_output_direction=feasible)


def search(parent, degree, count, relaxed):
    state, product, routes, body = find(parent, count, 3, degree, True, stop=FIRST, frontier=True)
    assert body[FIRST] == "CCX q7 q14 q15" and body[15767] == "CCX q15 q8 q30"
    assert all(row.startswith(("CX ", "CCX ")) and " if " not in row for row in body[FIRST:END])
    entry = state.q.copy()
    advance(state, body[FIRST:END])
    assert all(state.q[i] == entry[i] for i in range(WIDTH) if i not in TARGETS)
    assert all(set(q) <= {EMPTY} for q in [*entry, *state.q])
    if relaxed:
        return dict(first=FIRST, end=END, samples=sym.N, degree=degree,
                    input_masks=len(routes), **quadratic_span(entry, state.q, routes, product))
    p = bits(product[EMPTY])
    original = np.stack([bits(q.get(EMPTY, 0)) for q in entry])
    differences = [bits(entry[i].get(EMPTY, 0) ^ state.q[i].get(EMPTY, 0)) for i in TARGETS]
    desired = [a for value in differences for a in (value, value ^ p)]
    extras = [i for i in range(WIDTH) if i not in PORTS]
    matches = []
    caps = {-1: 0, **{wire: 0 for wire in extras}}
    for mask in sorted(routes):
        encoded = original.copy()
        for i in range(WIDTH):
            if mask >> i & 1:
                encoded[i] ^= p
        code = sum(encoded[i].astype(np.int32) << bit for bit, i in enumerate(PORTS))
        for wire in (-1, *extras):
            size = 1 << (len(PORTS) + (wire >= 0))
            keys = code if wire < 0 else code + (encoded[wire].astype(np.int32) << len(PORTS))
            total = np.bincount(keys, minlength=size)
            on = [constant_per_word(keys, v, total, size) for v in desired]
            allowed = [(i, j) for i in range(2) for j in range(2) if on[i] and on[2+j]]
            if allowed:
                caps[wire] += 1
                matches.append((mask, wire, allowed))
    return dict(first=FIRST, end=END, samples=sym.N, degree=degree, input_masks=len(routes),
                ports=PORTS, targets=TARGETS, tested_single_lent_wires=len(extras),
                successful_masks_per_lent_wire=caps, matches=matches)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--samples", type=int, default=4096)
    cli.add_argument("--degree", choices=(2, 3, 4), type=int, default=2)
    cli.add_argument("--relaxed", action="store_true")
    args = cli.parse_args()
    result = search(args.parent, args.degree, args.samples, args.relaxed)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: len(value) if isinstance(value, list) and key not in ("ports", "targets")
                      else value for key, value in result.items()}))


if __name__ == "__main__":
    main()
