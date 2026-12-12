"""Measure the width and sign implications of keeping A through the two output products."""

import argparse
from itertools import permutations, product
import json
from pathlib import Path

from probe import V_MEASURE, add, columns, inputs, parse, solve, tape, unpack, walk


A_COMPUTED = 15728
BEFORE_ARITHMETIC = 15695
F_SWAP = 15790
FIRST_F_READ = 16004
GUARDS = (1384, 1387, 1778, 1388)


def local_data(gates, panel):
    full = (1 << len(panel))-1
    early, late = None, None
    for pc, _, q, _, _, _ in walk(gates, panel, {}, stop=V_MEASURE+1):
        if pc == BEFORE_ARITHMETIC:
            p = q[20] ^ q[8]
            a = q[24]
            A = a & (full ^ p ^ q[8])
            c, d = q[7] ^ A ^ full, q[14] ^ A ^ full
            transfer = (c & d & (A ^ p)) ^ (A & (full ^ q[11]))
            H = (full ^ q[9]) & (p ^ q[8] ^ a)
        if pc == A_COMPUTED:
            assert A == q[15]
            early = q.copy()
        if pc == V_MEASURE:
            late = q.copy()
    assert early is not None and late is not None
    return full, A, H, transfer, early, late


def affine(values, full, excluded=None):
    basis = {}
    add(basis, full, 1 << 36)
    for i, value in enumerate(values):
        if i != excluded:
            add(basis, value, 1 << i)
    return basis


def sign_orders(B, u, v, transfer, full):
    pairs = {1: u, 2: v, 3: u ^ v}
    raw = {}
    for _, q in columns(B, full):
        add(raw, q)
    add(raw, transfer)
    rows = []
    for first, second in permutations(pairs, 2):
        early = raw.copy()
        add(early, pairs[second])
        for q in B:
            add(early, q & pairs[second])
        rows.append(dict(first=first, second=second, first_free=solve(early, pairs[first]) is not None,
                         last_free=solve(raw, pairs[second]) is not None))
    return rows


def assess(gates, panel):
    full, a, h, t, early, late = local_data(gates, panel)
    f, u, v = late[15], late[30], late[7]
    active = [q for i, q in enumerate(late) if i not in (7, 15, 30)]
    trials = []
    for name, values in (("original", [f]), ("dirty_f", [f ^ a]), ("keep_a_and_f", [f,a])):
        for with_h in (False, True):
            result = sign_orders(active + values + [h]*with_h, u, v, t, full)
            trials.append(dict(frame=name, H_allowed=with_h, orders=result,
                               both=sum(p["first_free"] and p["last_free"] for p in result)))
    consult = []
    for mask in product((False, True), repeat=len(GUARDS)):
        coins = dict(zip(GUARDS, mask))
        tested = 0
        for pc, _, q, _, stack, _ in walk(gates, panel, coins, stop=FIRST_F_READ+1):
            if pc <= F_SWAP:
                continue
            assert q[9] == f
            if stack != [True]:
                continue
            tested += 1
            recipe = solve(affine(q, full, excluded=9), a)
            if recipe is not None:
                consult.append(dict(coins=mask, first_cut=pc, tested_cuts=tested,
                                    controls=list(unpack(recipe))))
                break
        else:
            consult.append(dict(coins=mask, first_cut=None, tested_cuts=tested))
    outgoing = affine(late, full)
    return dict(inputs=len(panel), early_affine_rank=len(affine(early, full)),
                late_affine_rank=len(outgoing), late_rank_with_A=len(outgoing)+(solve(outgoing,a) is None),
                guard_axes=GUARDS, signed_measurements=trials, restoration=consult)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("report", type=Path)
    cli.add_argument("--samples", type=int, default=6144)
    args = cli.parse_args()
    _, body = tape(args.parent)
    result = assess(list(map(parse,body)), inputs(args.samples))
    args.report.write_text(json.dumps(result,indent=2)+"\n", encoding="utf-8")
    print(json.dumps({**result, "signed_measurements": [{k: v for k,v in z.items() if k != "orders"}
          for z in result["signed_measurements"]], "restoration": sum(
              s["first_cut"] is not None for s in result["restoration"])}))


if __name__ == "__main__":
    main()
