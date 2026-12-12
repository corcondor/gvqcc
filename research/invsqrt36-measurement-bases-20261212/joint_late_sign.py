"""Check whether both late measurement signs can share a CCZ after both HMRs."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from carry_joint import make_basis
from carry_paid_first import PUBLISHED
from hashlib import sha256
import kickmix
from probe import add, inputs, parse, separating_rows, solve, unpack, walk
from temporal import signs_basis


def audit(circuit, samples):
    assert sha256(circuit.read_bytes()).hexdigest() == PUBLISHED
    body = str(kickmix.Circuit.from_file(str(circuit))).splitlines()[23:]
    first = body.index("HMR q7 b1986")
    second = body.index("HMR q24 b2009")
    phase = next(i for i, row in enumerate(body) if i > second and row == "PUSH_CONDITION if b2009")
    panel = inputs(samples)
    full = (1 << len(panel)) - 1
    gates = list(map(parse, body))
    future = signs_basis(gates, panel, second + 1, None, None)[0]

    points = {second + 1, phase}
    for pc in range(second + 1, phase):
        if gates[pc].op in {"CCX", "CSWAP"}:
            points.add(pc + 1)
    active = {pc: q.copy() for pc, _, q, _, _, _ in
              walk(gates, panel, {1986: True, 2009: True}, stop=phase + 1)
              if pc in points | {first, second}}
    k = h = None
    hits = []
    for pc, _, q, _, _, _ in walk(gates, panel, {}, stop=phase + 1):
        if pc in active:
            assert q == active[pc], pc
        if pc == first:
            k = q[7]
        if pc == second:
            h = q[24]
        if pc not in points:
            continue
        assert k is not None and h is not None
        _, affine = make_basis(q, full, quadratic=False)
        independent = [q[term[0]] for term in affine if term]
        space = future.copy()
        monomials = 0
        for a, b, c in combinations(independent, 3):
            add(space, a & b & c)
            monomials += 1
        failures = {}
        for label, target in (("k", k), ("joint", k ^ h)):
            witness = separating_rows(space, target)
            if witness is not None:
                failures[label] = [int(panel[i]) for i in unpack(witness)]
        hits.append(dict(cut=pc, free_rank=len(future), cubic_rank=len(space),
                         monomials=monomials, k_fits="k" not in failures,
                         h_fits=solve(space, h) is not None, joint_fits="joint" not in failures,
                         dual_witnesses=failures))
    return dict(inputs=len(panel), measurement_cuts=[first, second], tested=hits)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("circuit", type=Path)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--samples", type=int, default=10000)
    args = cli.parse_args()
    r = audit(args.circuit, args.samples)
    args.receipt.write_text(json.dumps(r, indent=2) + "\n", encoding="utf-8")
    for row in r["tested"]:
        row["dual_witnesses"] = {key: len(value) for key, value in row["dual_witnesses"].items()}
    print(json.dumps(r))


if __name__ == "__main__":
    main()
