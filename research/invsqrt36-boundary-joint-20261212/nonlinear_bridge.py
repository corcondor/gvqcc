"""Allow nonlinear differences between arithmetic boundaries, preserving the observed phase."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from check_equations import add, solve
from route import EMPTY, WIDTH, advance, find, indices, sym


def vectors(polynomials):
    keys = {key for polynomial in polynomials for key in polynomial}
    keys.discard(EMPTY)
    ordered = [EMPTY, *sorted(keys, key=lambda k: sorted(map(str, k)))]
    return [sum(poly.get(key, 0) << (i * sym.N) for i, key in enumerate(ordered))
            for poly in polynomials]


def eliminate(basis, value):
    remainder = 0
    while value:
        lead = value.bit_length() - 1
        if lead in basis:
            value ^= basis[lead]
        else:
            bit = 1 << lead
            remainder ^= bit
            value ^= bit
    return remainder


def span(columns):
    rows = {}
    for value in columns:
        add(rows, value, 0)
    return {pivot: row for pivot, (row, _) in rows.items()}


def baseline_rank(original, product):
    p, *old = vectors([product, *original.q, sym.ONE])
    basis = {}
    kernel = []
    for i, wire in enumerate(old):
        relation = add(basis, wire, 1 << i)
        if relation is not None:
            kernel.append(relation)
    return len(basis), solve(basis, p), kernel


def candidate_rank(baseline, mask):
    rank, coordinate, kernel = baseline
    separates_kernel = any((law & mask).bit_count() & 1 for law in kernel)
    if coordinate is None:
        return rank + separates_kernel
    return rank - (not separates_kernel and (coordinate & mask).bit_count() % 2)


def restore_options(original, changed, product, desired, baseline):
    one, p, *encoded_and_old = vectors([sym.ONE, product, *changed.q, *original.q])
    encoded, old = encoded_and_old[:WIDTH], encoded_and_old[WIDTH:]
    basis = {}
    for value in [one, *encoded]:
        add(basis, value, 0)
    missing = [i for i, value in enumerate(old) if solve(basis, value) is None]
    if solve(basis, p) is None:
        if any(solve(basis, old[i] ^ p) is None for i in missing):
            return []
        mask = sum(1 << i for i in missing)
        return [mask] if mask and candidate_rank(baseline, mask) == len(basis) else []
    if missing:
        return []
    return [mask for mask in desired if candidate_rank(baseline, mask) == len(basis)]


def phase_difference(original, changed, row):
    instruction, _, condition = row.partition(" if ")
    op, *args = instruction.split()
    if op not in {"Z", "CZ", "CCZ", "Z_POW", "HMR"}:
        return {}, {}
    control = original.stack[-1]
    if condition:
        control = sym.mul(control, original.bits.get(condition, {}))
    wires = [int(q[1:]) for q in args if q.startswith("q")]
    a = b = control
    for wire in wires:
        a = sym.mul(a, original.q[wire])
        b = sym.mul(b, changed.q[wire])
    sign_only = op != "Z_POW" or Fraction(args[-1]) % 2 == 1
    return sym.add(a, b), control if sign_only else None


def joint_signs(state, debt, product):
    if not debt:
        return []
    # Every column is independent of the measurement bits, so the same
    # elimination can be reused for every coefficient of their joint polynomial.
    wires = [(i, q.get(EMPTY, 0)) for i, q in enumerate(state.q) if set(q) == {EMPTY}]
    features = [(sym.ALL, ()), *[(value, (i,)) for i, value in wires]]
    for (i, a), (j, b) in combinations(wires, 2):
        features.append((a & b, (i, j)))
    features.append((product[EMPTY], ("retained",)))
    basis = {}
    for j, (value, _) in enumerate(features):
        add(basis, value, 1 << j)
    repairs = []
    newest = {symbol: actual for actual, expr in state.bits.items()
              for symbol in expr if len(symbol) == 1 and expr == {symbol: sym.ALL}}
    for outcomes, target in debt.items():
        solution = solve(basis, target)
        if solution is None:
            return None
        names = []
        for outcome in outcomes:
            if frozenset((outcome,)) not in newest:
                return None
            names.append(newest[frozenset((outcome,))])
        for j in indices(solution):
            repairs.append((tuple(sorted(names)), features[j][1]))
    return repairs


def search(parent, degree, first, end, count, joint=False):
    baseline, product, routes, body = find(parent, count, 3, degree, True, stop=first, frontier=True)
    cuts = {}
    for pc in range(first, end):
        guard = baseline.stack[-1]
        unguarded = guard == sym.ONE and len(baseline.stack) == 1
        cuts[pc] = baseline.fork(), baseline_rank(baseline, product) if unguarded else None
        advance(baseline, body[pc:pc+1])
    desired = [sum(1 << i for i in wires) for w in (1, 2)
               for wires in combinations(range(WIDTH), w)]
    candidates = []
    debts_dropped = {}
    debt_fits = 0
    advanced = 0
    for mask, prefix in routes.items():
        changed = cuts[first][0].fork()
        for wire in indices(mask):
            changed.q[wire] = sym.add(changed.q[wire], product)
        signs = []
        debt = {}
        for pc in range(first, end):
            old, rank_info = cuts[pc]
            if pc != first and rank_info is not None:
                options = restore_options(old, changed, product, desired, rank_info)
                if options:
                    debt_fits += 1
                    repairs = joint_signs(changed, debt, product) if joint else []
                    if repairs is not None:
                        candidates.append(dict(start_mask=mask, prefix=prefix, recovery_pc=pc,
                                               recovered_masks=options, signs=signs, repairs=repairs))
                        break
            row = body[pc]
            delta, control = phase_difference(old, changed, row)
            if delta and not joint:
                if control is None or delta != sym.mul(control, product) or "HMR " in row and " if " in row:
                    debts_dropped[pc] = debts_dropped.get(pc, 0) + 1
                    break
                cond = row.split()[2] if row.startswith("HMR ") else row.partition(" if ")[2]
                signs.append((pc, cond))
            elif delta and control is None:
                debts_dropped[pc] = debts_dropped.get(pc, 0) + 1
                break
            advance(changed, [row])
            if joint and delta:
                if row.startswith("HMR "):
                    bit = row.split()[2]
                    delta = sym.mul(delta, changed.bits[bit])
                debt = sym.add(debt, delta)
        else:
            advanced += 1
    return dict(inputs=sym.N, degree=degree, start=first, end=end, starting_frames=len(routes),
                continuing_without_recovery=advanced, first_unrepaired_sign=debts_dropped,
                data_recoveries_tested=debt_fits, joint_repair=joint, recoveries=candidates)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--degree", type=int, choices=(2, 3, 4), default=2)
    cli.add_argument("--first", type=int, default=15762)
    cli.add_argument("--end", type=int, default=15815)
    cli.add_argument("--samples", type=int, default=4096)
    cli.add_argument("--joint", action="store_true")
    args = cli.parse_args()
    result = search(args.parent, args.degree, args.first, args.end, args.samples, args.joint)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({**result, "recoveries": len(result["recoveries"])}))


if __name__ == "__main__":
    main()
