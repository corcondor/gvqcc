"""Test the H-free measurement orders and paid signs against time-indexed free columns."""

import argparse
import ast
from itertools import permutations
import json
from pathlib import Path

from probe import (D_CCZ, D_MEASURE, U_CCZ, U_MEASURE, V_MEASURE, add, columns, fn_product,
                   inputs, parse, solve, tape, unpack, walk)


def admit(basis, labels, pc, q, full, limits=None):
    for wires, value in columns(q, full, limits):
        if add(basis, value, 1 << len(labels)):
            labels.append((pc, wires))


def signs_basis(gates, panel, start, watch, raw_coin, *, collect_order=False):
    """Span the quadratics after free affine gates and each nonlinear value update.

    The simulated raw history has only the indicated measurement bit set.
    Time and scope constraints are relaxed for the finite exclusion test.
    """
    full = (1 << len(panel)) - 1
    outcomes = {} if raw_coin is None else {raw_coin: True}
    target = state = None
    basis, labels = {}, []
    next_changed = None
    seen = {}
    for pc, gate, q, _, _, active in walk(gates, panel, outcomes):
        if collect_order and pc == V_MEASURE:
            state = q.copy()
        if pc == watch:
            assert active and gate.op == "CCZ"
            target = fn_product(q, gate.wires, full)
        if pc == start:
            admit(basis, labels, pc, q, full)
        if next_changed:
            admit(basis, labels, pc, q, full, limits=next_changed)
        next_changed = None
        if pc >= start and active:
            if gate.op == "CCX":
                next_changed = {gate.wires[-1]}
            elif gate.op == "CSWAP":
                next_changed = set(gate.wires[-2:])
        if pc in (15791, 15874, 16064, 17000, len(gates)-1):
            seen[pc] = len(basis)
    return basis, labels, seen, target, state


def orders(gates, panel):
    basis, labels, ranks, _, at = signs_basis(gates, panel, U_MEASURE+1, None, None,
                                             collect_order=True)
    assert at is not None
    full = (1 << len(panel)) - 1
    u, v = at[30], at[7]
    live = [w for i, w in enumerate(at) if i not in (7, 30)] + [full]
    directions = {1: u, 2: v, 3: u ^ v}
    rank_outside = dict((i, solve(basis, q) is None) for i, q in directions.items())
    augmented = basis.copy()
    for q in (u, v):
        add(augmented, q)
    result = []
    for first, second in permutations(directions, 2):
        joint = basis.copy()
        for wire in live:
            add(joint, directions[second] & wire)
        row = dict(first=first, second=second,
                   first_fits_with_retained_line=solve(joint, directions[first]) is not None,
                   second_fits_after_both_measured=solve(basis, directions[second]) is not None)
        result.append(row)
    return dict(inputs=len(panel), temporal_rank=len(basis), quotient_rank=len(augmented)-len(basis),
                outside=rank_outside, orders=result, ranks_by_cut=ranks)


def h_orders(gates, panel):
    """Resolve a paid first or last measurement with H available and test the other for free."""
    off, _, _, _, at = signs_basis(gates, panel, U_MEASURE+1, None, None, collect_order=True)
    on, _, _, _, _ = signs_basis(gates, panel, U_MEASURE+1, U_CCZ, 1778)
    assert at is not None
    state_with_h = None
    for pc, _, q, _, _, _ in walk(gates, panel, {1778: True}, stop=15770):
        if pc == 15769:
            state_with_h = q.copy()
    assert state_with_h is not None
    full = (1 << len(panel)) - 1
    h = state_with_h[7]
    live = [w for i, w in enumerate(at) if i not in (7, 30)] + [full]
    return dict(inputs=len(panel), temporal_h_off_rank=len(off), temporal_h_on_rank=len(on),
                recipes=test_orders(off, on, live, h, at[30], at[7]))


def test_orders(off, on, live, h, u, v):
    directions = {1: u, 2: v, 3: u ^ v}
    result = []
    # Permit the unchanged H-on/H-off future data paths, plus every local
    # quadratic which may be evaluated once the first chosen line is erased.
    # The second measurement cannot use the erased coordinate in a quadratic.
    for first, second in permutations(directions, 2):
        first_off = off.copy()
        first_on = on.copy()
        for wire in live:
            add(first_off, wire & directions[second])
            add(first_on, wire & directions[second])
            add(first_on, wire & h)
        add(first_on, h & directions[second])
        result.append(dict(first=first, second=second,
                           first_fits_h_off=solve(first_off, directions[first]) is not None,
                           first_fits_h_on=solve(first_on, directions[first]) is not None,
                           second_fits_h_off=solve(off, directions[second]) is not None,
                           second_fits_h_on=solve(on, directions[second]) is not None))
    return result


def earlier_factors(gates, panel, log):
    off, _, _, _, at = signs_basis(gates, panel, U_MEASURE+1, None, None, collect_order=True)
    on, _, _, _, _ = signs_basis(gates, panel, U_MEASURE+1, U_CCZ, 1778)
    full = (1 << len(panel))-1
    for pc, _, q, _, _, _ in walk(gates, panel, {}, stop=15696):
        if pc != 15695:
            continue
        r,y,s,a,C,D,j,G,qa,q4 = (q[i] for i in (2,11,8,24,7,14,19,9,23,4))
        p = q[20] ^ s
        A = a & (full ^ p ^ s)
        c, d = C ^ A ^ full, D ^ A ^ full
        e = c ^ d
        original = (e & (A ^ c ^ s)) ^ c ^ A
        h = (full ^ G) & (p ^ s ^ a)
    assert at is not None
    live = [w for i,w in enumerate(at) if i not in (7,30)] + [full]
    trials = []
    for line in log.read_text().splitlines():
        if line.startswith("check "):
            m = int(line.split()[1])
        elif line.startswith("rank 4 "):
            features = [full,r,y,p,s,a,e,j,G,qa,q4]
            diff = 0
            for i in unpack(m):
                diff ^= features[i+1]
            u = original ^ (e & diff)
            features.append(u)
            l = 0
            for i in unpack(2388 if m & 32 else 2324):
                l ^= features[i]
            v = (A ^ e ^ s) & l
            features.append(v)
            F = 0
            for source_a, source_b in ast.literal_eval(line.split(maxsplit=2)[2]):
                F ^= features[source_a] & features[source_b]
            mismatch = (F ^ at[15]).bit_count()
            if m == 128:
                assert at[30] == u and at[7] == v and mismatch == 0
            result = None if mismatch else test_orders(off, on, live, h, u, v)
            trials.append(dict(mask=m, output_mismatches=mismatch, order_checks=result))
    return dict(inputs=len(panel), temporal_h_off_rank=len(off), temporal_h_on_rank=len(on),
                variants=trials)


def phase(gates, panel, which):
    measure, watch, raw_coin = (U_MEASURE, U_CCZ, 1778) if which == "u" else (D_MEASURE, D_CCZ, 1388)
    basis, labels, ranks, target, _ = signs_basis(gates, panel, measure+1, watch, raw_coin)
    assert target is not None
    recipe = solve(basis, target)
    return dict(inputs=len(panel), target_pc=watch, only_nonzero_coin=raw_coin, rank=len(basis),
                rank_with_target=len(basis)+(recipe is None), ranks_by_cut=ranks,
                candidate=None if recipe is None else [labels[i] for i in unpack(recipe)])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--samples", type=int, default=24576)
    cli.add_argument("--mode", choices=("orders", "orders-h", "earlier-factors", "u", "d"), required=True)
    cli.add_argument("--factor-log", type=Path)
    args = cli.parse_args()
    _, body = tape(args.parent)
    gates = list(map(parse, body))
    panel = inputs(args.samples)
    if args.mode == "orders":
        result = orders(gates, panel)
    elif args.mode == "orders-h":
        result = h_orders(gates, panel)
    elif args.mode == "earlier-factors":
        if args.factor_log is None:
            cli.error("--factor-log is required in earlier-factors mode")
        result = earlier_factors(gates, panel, args.factor_log)
    else:
        result = phase(gates, panel, args.mode)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if "variants" in result:
        print(json.dumps({**result, "variants": [
            {**z, "order_checks": None if z["order_checks"] is None else sum(
                case["first_fits_h_on"] and case["second_fits_h_on"] for case in z["order_checks"])}
            for z in result["variants"]]}))
    else:
        print(json.dumps({**result, "candidate": len(result["candidate"]) if result.get("candidate") else None}))


if __name__ == "__main__":
    main()
