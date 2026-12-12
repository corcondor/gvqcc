"""Lift the eleven-product carry trace into the global live and suffix spaces."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

from affine_screen import PARENT, PARENT_SHA, enclosing_blocks
from circuit import add, parse, replay, sample, solve, tape

sys.path.insert(0, str(PARENT.parent))
from triple_shared import PUBLISHED_TERMS, WIRES, basis, intersection_matrix, linear

BEGIN, END = 18961, 19206
OUTPUTS = (3, 4, 7, None, 9, None, 10, None, 11, 6, 8)


def add_quadratics(matrix, columns):
    for value in columns:
        add(matrix, value)
    for a, b in combinations(columns, 2):
        add(matrix, a & b)


def trace(entrance, exit, full):
    x = [full, *(entrance[i] for i in WIRES)]
    y = [full, *(exit[i] for i in WIRES)]
    b = basis(x)
    assert len(b) == 11
    for (a, z, c), index in zip(PUBLISHED_TERMS, OUTPUTS, strict=True):
        value = (linear(b, a) & linear(b, z)) ^ linear(b, c)
        if index is not None:
            assert value == y[index]
        b.append(value)
    return b


def closure(trace, target, phase_space, degree=2):
    u = basis(target)
    levels = [len(u)]
    while True:
        allowed = phase_space.copy()
        add_quadratics(allowed, u)
        if degree >= 3:
            for a, b, c in combinations(u, 3):
                add(allowed, a & b & c)
        nxt = intersection_matrix(trace, allowed)
        if len(u) == len(nxt):
            return u, levels
        u = nxt
        levels.append(len(u))


def partial_uncompute(b, target, external, phases):
    product_levels = []
    # Reverse data expression graphs produce a sufficient pool of possible
    # live directions, with phase debt allowed after the output.
    for j in range(len(PUBLISHED_TERMS), -1, -1):
        pool = basis(b[:11+j] + external)
        recovered, ranks = closure(pool, intersection_matrix(pool, target), phases)
        pull = phases.copy()
        add_quadratics(pull, recovered)
        unavailable = [i for i in range(11+j) if solve(pull, b[i]) is None]
        product_levels.append({"products_available": j, "trace_rank": len(pool),
                               "recoverable": ranks, "unavailable_directions": unavailable})
    return product_levels


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--inputs", type=int, default=18432)
    cli.add_argument("--cubic", action="store_true")
    args = cli.parse_args()
    _, rows = tape(PARENT, PARENT_SHA)
    gates = list(map(parse, rows))
    cuts = {BEGIN, END}
    for a,b in enclosing_blocks(rows):
        if b <= END or b >= len(rows):
            continue
        if any(gates[i].op in {"CCX", "CSWAP"} for i in range(a,b)):
            cuts.add(b)
    xs = sample(args.inputs, seed=21272)
    states = replay(gates, xs, cuts)
    full = (1 << len(xs))-1
    entrance, final = states[BEGIN].q, states[END].q
    b = trace(entrance, final, full)
    spectators = [value for i, value in enumerate(entrance) if i not in WIRES]
    assert all(a == final[i] for i, a in enumerate(entrance) if i not in WIRES)
    b_all = basis(b + spectators)
    target = basis([full, *final])
    target_matrix = {}
    for value in target:
        add(target_matrix, value)
    phases = {}
    increases = []
    for pc in sorted(cuts-{BEGIN}):
        was = len(phases)
        add_quadratics(phases, basis([full, *states[pc].q]))
        if len(phases) != was:
            increases.append([pc, len(phases)])
    y = basis([full, *(final[i] for i in WIRES)])
    assert len(basis(b)) == len(b) == 22
    recovered, levels = closure(b_all, target, phases)
    result = {
        "integrated_parent_window": [BEGIN, END],
        "sample_inputs": len(xs),
        "measurement_history": "all zero",
        "global_entrance_rank_including_constant": len(basis([full, *entrance])),
        "global_exit_rank_including_constant": len(target),
        "global_trace_rank_including_constant": len(b_all),
        "original_local_trace_rank": len(b),
        "local_free": closure(b, y, {})[1],
        "global_exit_free": closure(b_all, target, {})[1],
        "global_suffix_free": levels,
        "newly_available_trace_directions": len(intersection_matrix(b, phases)),
        "suffix_phase_basis_increases": increases,
        "unrecovered_trace_indices": [i for i,v in enumerate(b) if v not in recovered and
                                      len(basis(recovered+[v])) > len(recovered)],
        "reverse_prefix_relaxation": partial_uncompute(b, target_matrix, spectators, phases),
    }
    if args.cubic:
        result["global_suffix_cubic_relaxation"] = closure(b_all,target,phases,degree=3)[1]
    args.receipt.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")
    print({k:v for k,v in result.items() if k not in ("suffix_phase_basis_increases", "reverse_prefix_relaxation")},
          flush=True)


if __name__ == "__main__":
    main()
