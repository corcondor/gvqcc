"""Solve the CCX at the failed carry boundary with one new product of live affine forms."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from check_equations import add, modes, polar_rank, solve
from route import EMPTY, WIDTH, find, indices, sym


CUT = 15762
CONSUMER = (7, 14)
TARGET = 15


def quadratic_check(encoded, wires, wanted, P):
    live = [encoded[i] for i in wires]
    pairs = list(combinations(range(len(live)), 2))
    features = [sym.ALL, *live, *(live[i] & live[j] for i, j in pairs)]
    basis, kernel = {}, []
    for j, value in enumerate(features):
        relation = add(basis, value, 1 << j)
        if relation is not None:
            kernel.append(relation)
    fits = []
    for flip, target in enumerate((wanted, wanted ^ P)):
        point = solve(basis, target)
        if point is None:
            continue
        item = dict(target_flip=flip, nullity=len(kernel))
        if len(kernel) <= 14:
            item["min_polar_rank"] = min(
                polar_rank(point ^ k, len(live), pairs, len(live)+1) for k in modes(kernel)
            )
        fits.append(item)
    return fits


def search(parent, degree, count, all_quadratic=False):
    state, stored, routes, body = find(parent, count, 3, degree, True, stop=CUT, frontier=True)
    assert body[CUT] == "CCX q7 q14 q15"
    assert all(not m for poly in state.q for m in poly)
    assert set(stored) == {EMPTY}
    P = stored[EMPTY]
    indices_used = [i for i in range(WIDTH) if i != TARGET]
    values = [state.q[i].get(EMPTY, 0) for i in range(WIDTH)]
    wanted = values[CONSUMER[0]] & values[CONSUMER[1]]
    fixed_forms = {1 << i for i in indices_used}
    fixed_forms.update((1 << wire) | (1 << i) for wire in CONSUMER for i in indices_used if i != wire)
    fixed_forms = sorted(fixed_forms)
    answers = []
    quadratic_fits = []
    without_affine_completions = 0

    for mask in sorted(routes):
        encoded = [v ^ (P if mask >> i & 1 else 0) for i, v in enumerate(values)]
        if all_quadratic:
            if fits := quadratic_check(encoded, indices_used, wanted, P):
                quadratic_fits.append((mask, fits))
            continue
        basis = {}
        add(basis, sym.ALL, 1)
        for i in indices_used:
            add(basis, encoded[i], 1 << (i+1))
        if solve(basis, P) is None:
            without_affine_completions += 1
        for fixed in fixed_forms:
            control = 0
            for i in indices(fixed):
                control ^= encoded[i]
            span = basis.copy()
            for i in indices_used:
                add(span, control & encoded[i], 1 << (i+WIDTH+1))
            for flip, target in enumerate((wanted, wanted ^ P)):
                theta = solve(span, target)
                if theta is None:
                    continue
                affine = theta & ((1 << (WIDTH+1)) - 1)
                second = theta >> (WIDTH+1)
                answers.append(dict(input_mask=mask, output_mask=mask ^ (flip << TARGET), left=fixed,
                                    right=second, affine=affine, target_flip=flip))
    if all_quadratic:
        return dict(cut=CUT, samples=sym.N, degree=degree, input_masks=len(routes),
                    candidate_output_masks=2*len(routes), quadratic_fits=quadratic_fits)
    return dict(cut=CUT, samples=sym.N, degree=degree, input_masks=len(routes),
                cases_where_retained_product_is_affinely_independent=without_affine_completions,
                fixed_first_factors=len(fixed_forms), equations=len(routes)*len(fixed_forms)*2,
                solutions=answers)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("--degree", choices=(2, 3, 4), type=int, default=2)
    cli.add_argument("--samples", type=int, default=4096)
    cli.add_argument("--all-quadratic", action="store_true")
    args = cli.parse_args()
    result = search(args.parent, args.degree, args.samples, args.all_quadratic)
    args.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    key = "quadratic_fits" if args.all_quadratic else "solutions"
    print(json.dumps({**result, key: len(result[key])}))


if __name__ == "__main__":
    main()
