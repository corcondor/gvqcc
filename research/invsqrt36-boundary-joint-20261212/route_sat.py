"""Search every constant-offset mask, with exact affine reframing and HMR sign transport."""

import argparse
from functools import reduce
import json
from pathlib import Path

import z3

from route import (EMPTY, FIRST, LAST, PRODUCTS, TARGET, WIDTH, advance, dependencies,
                   indices, parse, promised_product, sampled_state, samples, shared_relation,
                   step_rules, sym)


def check_bit(model, expr):
    return z3.is_true(model.eval(expr, model_completion=True))


def mask_of(model, wires):
    return sum(1 << i for i, x in enumerate(wires) if check_bit(model, x))


def decodable(mask, relations):
    return z3.Or(*(reduce(z3.Xor, (mask[i] for i in indices(row & ((1 << WIDTH) - 1))),
                            z3.BoolVal(False)) for row in relations))


def find(parent, degree, count):
    _, body = parse(parent)
    state = sampled_state(samples(count))
    produced, wire, _ = PRODUCTS[degree]
    advance(state, body[:produced])
    product = state.q[wire]
    assert product and set(product) == {EMPTY}
    advance(state, body[produced:FIRST])
    assert not state.q[wire]

    solver = z3.Solver()
    solver.set(timeout=45000)
    live = [z3.BoolVal(i == wire) for i in range(WIDTH)]
    reframes = []
    rules = []
    probes = {}
    for pc in range(FIRST, LAST+1):
        if state.stack == [sym.ONE] and (relations := dependencies(state)):
            before = live
            live = [z3.Bool(f"f{pc}_{i}") for i in range(WIDTH)]
            same = z3.And(*(x == y for x, y in zip(before, live, strict=True)))
            solver.add(z3.Or(same, z3.And(decodable(before, relations), decodable(live, relations))))
            reframes.append((pc, before, live, relations, z3.Not(same)))
        if pc in (15719, 15740, 15763, 15768, 15778, 15850, LAST):
            probes[pc] = z3.Or(*live)
            status = solver.check(probes[pc])
            if status != z3.sat:
                return dict(degree=degree, inputs=sym.N, status=str(status), no_live_offset_at=pc,
                            checkpoints=list(probes), solver_version=z3.get_version_string())
        if pc == LAST:
            break
        inspected, allowed = step_rules(state, body[pc], product, allow_signs=True)
        if inspected:
            current = live
            predicates = {pattern: z3.And(*(current[q] == bool(pattern >> j & 1)
                                             for j, q in enumerate(inspected)))
                          for pattern in allowed}
            solver.add(z3.Or(*predicates.values()))
            targets = {i for delta, _ in allowed.values() for i in indices(delta)}
            if targets:
                live = current.copy()
                for i in targets:
                    flipped = z3.Or(*(predicates[p] for p, (delta, _) in allowed.items() if delta >> i & 1))
                    live[i] = z3.Bool(f"g{pc}_{i}")
                    solver.add(live[i] == z3.Xor(current[i], flipped))
            rules.append((pc, current, inspected, allowed))
        advance(state, body[pc:pc+1])

    solver.add(*(x == bool(TARGET >> i & 1) for i, x in enumerate(live)))
    status = solver.check()
    result = dict(degree=degree, inputs=sym.N, status=str(status), checkpoints=list(probes),
                  final_product_matches=(product == promised_product(state, degree)),
                  solver_version=z3.get_version_string(), assertions=len(solver.assertions()))
    if status != z3.sat:
        return result
    model = solver.model()
    actions = [item[-1] for item in reframes]
    used = sum(check_bit(model, x) for x in actions)
    while used:
        status = solver.check(z3.AtMost(*actions, used - 1))
        if status != z3.sat:
            break
        model = solver.model()
        used = sum(check_bit(model, x) for x in actions)
    schedule = []
    for pc, before, after, relations, changed in reframes:
        if check_bit(model, changed):
            a, b = mask_of(model, before), mask_of(model, after)
            schedule.append((pc, a, b, shared_relation(relations, a, b)))
    signs = []
    for pc, before, inspected, allowed in rules:
        pattern = sum(check_bit(model, before[q]) << j for j, q in enumerate(inspected))
        _, sign = allowed[pattern]
        if sign is not None:
            signs.append((pc, sign))
    return dict(result, schedule=schedule, signs=signs)


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("parent", type=Path)
    args.add_argument("output", type=Path)
    args.add_argument("--degree", type=int, choices=PRODUCTS, required=True)
    args.add_argument("--samples", type=int, default=4096)
    options = args.parse_args()
    result = find(options.parent, options.degree, options.samples)
    options.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
