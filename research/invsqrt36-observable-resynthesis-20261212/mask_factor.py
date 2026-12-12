"""Find b1403 masks from the positive support at later arithmetic cuts."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys

from affine_screen import PARENT, PARENT_SHA, enclosing_blocks
from circuit import PATH_DIR, add, parse, replay, sample, solve, tape
from controlled_linear import CONSTANT, IDENTITY, evaluate, forms_from_mask
from deferred_mask import AFTER, MEASURE
from quadratic_factor import completion, coordinates


def mask_space(q, full, target):
    forms, columns = coordinates(IDENTITY, q, full)
    restricted = {}
    relations = []
    for i, column in enumerate(columns):
        relation = solve(restricted, column & target)
        if relation is None:
            add(restricted, column & target, 1 << i)
        else:
            relations.append(1 << i ^ relation)
    masks = [forms_from_mask(forms, relation) for relation in relations]
    return forms, columns, masks


def candidate_phases(q, full, target, statistics, sat_ms):
    _, _, generators = mask_space(q, full, target)
    statistics[f"mask_space_dimension_{len(generators)}"] += 1
    # Start with the whole support-annihilator space when it is small.
    # When it is larger, use all its basis vectors and pairwise sums.
    if len(generators) <= 6:
        pool = [forms_from_mask(generators, m) for m in range(1, 1 << len(generators))]
    else:
        pool = generators + [a ^ b for a,b in combinations(generators,2)]
    table = {mask: full ^ evaluate(mask, q, full) for mask in pool}
    for a,b in combinations(sorted(table),2):
        if a ^ b in table and b > (a ^ b):
            continue
        care = table[a] & table[b]
        assert care & target == target
        statistics["mask_pairs"] += 1
        qmask = [v & care for v in q]
        # Allow every live affine form (and one product of forms) on the mask.
        # The fit is allowed to be arbitrary outside the mask.
        clean = next((i for i,v in enumerate(q) if not v), None)
        if clean is None:
            continue
        fit = completion(target, qmask, 1 << clean, care, statistics,
                         scan_nullity=6, max_sat_ms=sat_ms)
        if fit is not None:
            yield (CONSTANT ^ a, CONSTANT ^ b, *fit, clean)


def validate(rows, cut, recipe):
    sys.path.insert(0, str(PATH_DIR))
    from sym import State, add as xor, mul, ONE
    m,n,l,a,b,clean = recipe
    original = State()
    original.apply(rows[:MEASURE])
    target = original.q[23]
    canonical = original.fork()
    original.apply(rows[MEASURE:AFTER], edited=True)
    canonical.apply([rows[MEASURE]], edited=True)
    assert original.q == canonical.q and original.stack == canonical.stack
    assert xor(original.sign, canonical.sign) == mul(target, canonical.bits["b1403"])
    canonical.apply(rows[AFTER:cut])

    def value(form):
        acc = ONE if form & CONSTANT else {}
        for i in range(36):
            if form >> i & 1:
                acc = xor(acc, canonical.q[i])
        return acc

    guard = canonical.bits["b1403"]
    calculated = mul(mul(value(m), value(n)), xor(value(l), mul(value(a), value(b))))
    delta = xor(mul(guard, target), mul(guard, calculated))
    if a and mul(guard, canonical.q[clean]):
        return False, {"scratch_nonzero": clean}
    if delta:
        k = min(delta, key=len)
        v = delta[k]
        return False, {"x": (v & -v).bit_length(), "coins": sorted(map(str, k))}
    return True, {}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--inputs", type=int, default=3000)
    cli.add_argument("--cuts", type=int, default=26)
    cli.add_argument("--stride", type=int, default=1)
    cli.add_argument("--sat-ms", type=int, default=0)
    args = cli.parse_args()
    _, rows = tape(PARENT,PARENT_SHA)
    gates = [parse(r) for r in rows]
    cuts = [AFTER]+[b for a,b in enclosing_blocks(rows) if AFTER < b < len(rows)
                    and any(gates[i].op in {"CCX","CSWAP"} for i in range(a,b))]
    cuts = cuts[::args.stride][:args.cuts]
    xs = sample(args.inputs, seed=140391894)
    states = replay(gates, xs, {*cuts, MEASURE})
    full = (1 << len(xs))-1
    target = states[MEASURE].q[23]
    statistics = Counter()
    result = {"sample_inputs": len(xs), "probed_cuts": cuts, "statistics": statistics,
              "target_nonzero_in_sample": target.bit_count(), "sample_counterexamples": []}
    for cut in cuts:
        for recipe in candidate_phases(states[cut].q, full, target, statistics, args.sat_ms):
            okay, details = validate(rows, cut, recipe)
            if okay:
                result["exact"] = {"cut": cut, "recipe": recipe}
                break
            result["sample_counterexamples"].append({"cut":cut,"recipe":recipe,"witness":details})
        if "exact" in result:
            break
    print(statistics, "exact:", result.get("exact"), flush=True)
    args.receipt.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
