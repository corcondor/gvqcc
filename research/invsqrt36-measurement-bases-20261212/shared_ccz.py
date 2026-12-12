"""Try to share the U and D paid signs after both measurement bits are available."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import random

from probe import (D_CCZ, D_MEASURE, U_CCZ, add, fn_product, inputs, parse, solve, tape, unpack, walk)
from temporal import admit


CUTS = (15789, 15791, 15792, 15801, 15828, 15834, 15844, 15862, 15863, 15873, 15899,
        15911, 15912, 15921, 15926, 15938, 15955, 16060, 16064, 16085)


def remainder(basis, value):
    unspanned = 0
    while value:
        lead = value.bit_length()
        if lead in basis:
            value ^= basis[lead][0]
        else:
            bit = 1 << (lead-1)
            unspanned |= bit
            value ^= bit
    return unspanned


def projections(basis, length, count=64):
    # Solve the dual equations on the pivot positions with free coordinates fixed.
    rows = sorted(basis.items())
    free = ((1 << length)-1) ^ sum(1 << (pivot-1) for pivot, _ in rows)
    rng = random.Random(17781388)
    result = []
    for _ in range(count):
        vector = rng.getrandbits(length) & free
        for pivot, (column, _) in rows:
            if (vector & column).bit_count() & 1:
                vector ^= 1 << (pivot-1)
        result.append(vector)
    return result


def digest(checks, column):
    return sum(((v & column).bit_count() & 1) << i for i, v in enumerate(checks))


def trail(gates, panel, two):
    full = (1 << len(panel))-1
    coins = {1778: True, 1388: two}
    basis, labels = {}, []
    captures = {}
    target = 0
    next_changed = None
    for pc, gate, q, _, _, active in walk(gates, panel, coins):
        if pc == U_CCZ or (two and pc == D_CCZ):
            assert active
            target ^= fn_product(q, gate.wires, full)
        if pc in CUTS:
            captures[pc] = q.copy()
        if pc == D_MEASURE+1:
            admit(basis, labels, pc, q, full)
        if next_changed:
            admit(basis, labels, pc, q, full, limits=next_changed)
        next_changed = None
        if pc >= D_MEASURE+1 and active:
            if gate.op == "CCX":
                next_changed = {gate.wires[-1]}
            elif gate.op == "CSWAP":
                next_changed = set(gate.wires[-2:])
    return basis, labels, target, captures


def search(gates, panel, two):
    basis, labels, target, captures = trail(gates, panel, two)
    direct = solve(basis, target)
    if direct is not None:
        return dict(inputs=len(panel), both_coins=two, rank=len(basis), all_free=True,
                    free_terms=[labels[j] for j in unpack(direct)])

    checks = projections(basis, len(panel))
    projected_target = digest(checks, target)
    assert projected_target != 0
    actual_target = remainder(basis, target)
    cuts = []
    for pc, q in captures.items():
        nonzero = [i for i, column in enumerate(q) if column]
        hashes = {iii: digest(checks, q[iii[0]] & q[iii[1]] & q[iii[2]])
                  for iii in combinations(nonzero, 3)}
        passing = 0
        for a, b in combinations(nonzero, 2):
            compressed = {}
            other = [i for i in nonzero if i not in (a, b)]
            for i in other:
                add(compressed, hashes[tuple(sorted((a, b, i)))], 1 << i)
            if solve(compressed, projected_target) is None:
                continue
            passing += 1
            exact = {}
            p = q[a] & q[b]
            for i in other:
                add(exact, remainder(basis, p & q[i]), 1 << i)
            solution = solve(exact, actual_target)
            if solution is None:
                continue
            third = 0
            for i in unpack(solution):
                third ^= q[i]
            free = solve(basis, target ^ (p & third))
            assert free is not None
            return dict(inputs=len(panel), both_coins=two, rank=len(basis), all_free=False,
                        candidate=dict(cut=pc, factors=[a, b, list(unpack(solution))],
                                       free_terms=[labels[j] for j in unpack(free)]))
        cuts.append((pc, len(hashes), passing))
    return dict(inputs=len(panel), both_coins=two, rank=len(basis), all_free=False,
                candidate=None, checked_cuts=cuts, affine_third_factor=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("report", type=Path)
    p.add_argument("--samples", type=int, default=24576)
    p.add_argument("--both", action="store_true")
    args = p.parse_args()
    _, body = tape(args.parent)
    report = search(list(map(parse, body)), inputs(args.samples), args.both)
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k not in ("candidate", "free_terms")}))
    if report.get("candidate"):
        result = report["candidate"]
        print(json.dumps({**result, "free_terms": len(result["free_terms"])}))


if __name__ == "__main__":
    main()
