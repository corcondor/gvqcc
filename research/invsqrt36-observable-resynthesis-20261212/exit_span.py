"""Measure swap/output bounds and try removing gates with an affine exit map."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from affine_screen import PARENT, PARENT_SHA
from circuit import add, parse, replay, run, sample, solve, tape
from controlled_linear import AFFINE_OPS, PRODUCT_OPS, exact_window, indices, pure_windows


def space(q, full):
    basis = {}
    add(basis, full, 1)
    for i, value in enumerate(q):
        add(basis, value, 2 << i)
    return basis


def residue(basis, value):
    for pivot, (row, _) in sorted(basis.items(), reverse=True):
        if value >> (pivot - 1) & 1:
            value ^= row
    return value


def quadratic_bound(before, after, full):
    affine = space(before, full)
    targets = {}
    for column in after:
        add(targets, residue(affine, column))
    lower = len(targets)
    if not lower:
        return 0, 0
    quadratics = {**affine}
    for a, b in combinations(before, 2):
        add(quadratics, a & b)
    quotient = {}
    for value, _ in targets.values():
        add(quotient, residue(quadratics, value))
    # At an r-product realization, with r independent outputs modulo
    # entrance, the first new direction must belong to both spaces.
    in_quadratic = lower - len(quotient)
    return lower + (in_quadratic == 0), in_quadratic


def affine_map(src, dst, full):
    basis = space(src, full)
    if any(solve(basis, value) is None for value in dst):
        return None
    left, right = space(src, full), space(dst, full)
    if len(left) != len(right):
        return None

    def reduced(q):
        q = list(q)
        code = []
        fixed = {}
        add(fixed, full, 1 << 36)
        for i, value in enumerate(q):
            recipe = solve(fixed, value)
            if recipe is None:
                add(fixed, value, 1 << i)
            else:
                for j in indices(recipe & ((1 << 36)-1)):
                    code.append(f"CX q{j} q{i}")
                if recipe >> 36:
                    code.append(f"X q{i}")
                q[i] = 0
        return q, code

    src, code = reduced(src)
    dst, undo = reduced(dst)
    si = [i for i, v in enumerate(src) if v]
    di = [i for i, v in enumerate(dst) if v]
    assert len(si) == len(di)
    current = list(src)
    # Permute independent source rows onto independent output positions.
    for a, b in zip(sorted(set(si)-set(di)), sorted(set(di)-set(si)), strict=True):
        code.append(f"SWAP q{a} q{b}")
        current[a], current[b] = current[b], current[a]
    source = space(current, full)
    # The invertible map among independent rows is computed by reducing its
    # coefficient matrix to identity and reversing that row reduction.
    matrix = [solve(source, dst[i]) for i in di]
    assert all(value is not None for value in matrix)
    swaps = []
    for i, pivot in enumerate(di):
        k = next(j for j in range(i, len(di)) if matrix[j] & (2 << pivot))
        if i != k:
            matrix[i], matrix[k] = matrix[k], matrix[i]
            swaps.append(f"SWAP q{di[i]} q{di[k]}")
        for j, value in enumerate(matrix):
            if j != i and value & (2 << pivot):
                matrix[j] ^= matrix[i]
                swaps.append(f"CX q{di[i]} q{di[j]}")
        if matrix[i] & 1:
            matrix[i] ^= 1
            swaps.append(f"X q{di[i]}")
    assert matrix == [2 << i for i in di]
    return code + swaps[::-1] + undo[::-1]


def trial(gates, start, end, skip, state, full):
    q = state.copy()
    for i in range(start, end):
        if i != skip:
            q.step(gates[i], full, {}, track_phase=False)
    return q.q


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--all-data", action="store_true")
    cli.add_argument("--size", default="2,3,4,5,6")
    args = cli.parse_args()
    _, rows = tape(PARENT, PARENT_SHA)
    gates = list(map(parse, rows))
    groups = [(639, 716), (7431, 7437), (8298, 8314), (19338, 19522)]
    windows = set(pure_windows(gates, list(map(int,args.size.split(","))), not args.all_data)) | set(groups)
    # All accepted exact checks start and end outside condition blocks.
    from affine_screen import enclosing_blocks
    cuts = {0,*[end for _,end in enclosing_blocks(rows)]}
    windows = {(a,b) for a,b in windows if a in cuts and b in cuts}
    xs = sample(4096, seed=54)
    full = (1 << len(xs)) - 1
    states = replay(gates, xs, {a for a, _ in windows})
    results = []
    counts = Counter()
    failures = []
    for a, b in sorted(windows, key=lambda w: (w[1]-w[0], *w)):
        state = states[a]
        parent = run(gates, a, b, state, full).q
        paid = [i for i in range(a, b) if gates[i].op in PRODUCT_OPS]
        assert all(gates[i].op in (AFFINE_OPS | PRODUCT_OPS) for i in range(a, b))
        bound, initial = quadratic_bound(state.q, parent, full)
        result = dict(window=[a,b], paid=len(paid), lower_bound=bound,
                      initially_quadratic_output_directions=initial)
        if bound == len(paid):
            counts["tight_lower_bound"] += 1
        else:
            for pc in paid:
                if not args.all_data and not any(gates[i].op == "CSWAP" for i in paid):
                    continue
                counts["single_omission_tested"] += 1
                simulated = trial(gates, a, b, pc, state, full)
                bridge = affine_map(simulated, parent, full)
                if bridge is None:
                    continue
                body = rows[a:pc] + rows[pc+1:b] + bridge
                old, new = exact_window(rows, a, b, body)
                if old.q == new.q:
                    counts["exact_affine_bridges"] += 1
                    result.update(omitted=pc, replacement=body)
                    print("Exact affine exit map", a, b, "omitting", pc, flush=True)
                    break
                counts["sample_only_bridges"] += 1
                failures.append([a,b,pc])
        results.append(result)
    args.receipt.write_text(json.dumps(dict(counts=counts, groups=groups, windows=results,
                                           sample_failures=failures), indent=2) + "\n", encoding="utf-8", newline="\n")
    print(len(windows), counts, flush=True)


if __name__ == "__main__":
    main()
