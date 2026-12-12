"""Support and delayed-restoration screens for inactive wires across the 14-addition region."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

import csa_search as algebra
from build_csa import FLEX, FLEX_SHA, sym, tape

SIBLING = Path(__file__).resolve().parent.parent / "invsqrt36-suffix-carry-20261212"
sys.path.insert(0, str(SIBLING))
from circuit import State, parse

START = 9235
STOP = 11187
SPECTATORS = (13, 17, 28)
LAST_SAFE_CUT = 19386


def partition(values, removed):
    # The caller has proved that values are independent of measurement history.
    data_mask = ((1 << 36) - 1) ^ sum(1 << w for w in removed)
    active = values & np.uint64(data_mask)
    order = np.argsort(active)
    sorted_active = active[order]
    split = np.r_[0, 1 + np.flatnonzero(sorted_active[1:] != sorted_active[:-1]), len(active)]
    multiplicities = np.diff(split)
    at = int(multiplicities.argmax())
    maximum = int(multiplicities[at])
    old_values = sorted(int(x) + 1 for x in order[split[at]:split[at + 1]])
    words=[int(values[x-1]) for x in old_values]
    pattern=[sum(((word>>w)&1)<<j for j,w in enumerate(removed)) for word in words]
    assert len(set(pattern))==maximum
    return {"removed": removed, "max_fiber": maximum, "example_x": old_values,
            "example_unchanged_word": int(sorted_active[split[at]]), "example_removed_words": pattern,
            "distinct_unchanged_words": int(len(multiplicities)),
            "larger_than_capacity": int((multiplicities > (1 << (len(removed) - 1))).sum())}


def scale_four(values):
    # Compare x and 4*x after projecting out the three idle wires.
    stable = np.uint64(((1 << 36) - 1) ^ sum(1 << w for w in SPECTATORS))
    n = len(values) // 4
    a = values[:n] & stable
    b = values[3:4*n:4] & stable
    disagreement = np.flatnonzero(a != b)
    return {"paired_x":n, "different_words":int(len(disagreement)),
            "first_different_x":[int(i)+1 for i in disagreement[:10]]}


def full_packing(rows):
    state = sym.State()
    state.apply(rows[:START])
    evidence = []
    for cut in (START, STOP):
        if cut == STOP:
            state.apply(rows[START:STOP])
        values = np.zeros(sym.N, dtype=np.uint64)
        for wire, col in enumerate(state.q):
            assert not col or col.keys() == {frozenset()}
            mask = col.get(frozenset(), 0)
            bits = np.unpackbits(np.frombuffer(mask.to_bytes((sym.N + 7) // 8, "little"), dtype=np.uint8),
                                 bitorder="little")[:sym.N]
            values |= bits.astype(np.uint64) << wire
        # Data are injective when all wires are retained, even if measurement
        # outcomes from the prefix are fixed.
        sorted_values = np.sort(values)
        assert not np.any(sorted_values[:-1] == sorted_values[1:])
        del sorted_values
        tests = [partition(values, pair) for pair in ((13, 17), (13, 28), (17, 28), SPECTATORS)]
        evidence.append({"cut":cut, "tests":tests, "scale_four":scale_four(values)})
    return evidence


def fit_product(packed, full, target):
    """Can a conjunction of affine factors equal the target on this panel?"""
    _, null = algebra.basis([v & target for v in packed])
    generators, values = [], []
    echelon = {}
    for h in null:
        new = algebra.lin(packed, h)
        if new and algebra.extend(echelon, new, len(values)) is None:
            values.append(new)
            generators.append(h)
    predicted = full
    for v in values:
        predicted &= full ^ v
    if predicted != target:
        return None
    return generators


def polar_rank(representation, size, pairs):
    rows = [0] * size
    for k, (i, j) in enumerate(pairs, start=size):
        if representation >> k & 1:
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return len(algebra.basis(rows)[0])


def rank_cost(packed, value):
    quadratic = packed.copy()
    pairs = [(i, j) for i in range(1, len(packed)) for j in range(i+1, len(packed))]
    quadratic.extend(packed[i] & packed[j] for i, j in pairs)
    rows, _ = algebra.basis(quadratic)
    proposed = algebra.solve(rows, value)
    if proposed is None:
        return len(rows), None, None
    return len(rows), proposed, polar_rank(proposed, len(packed), pairs) // 2


def panel():
    rng = np.random.default_rng(44825)
    pieces = [np.arange(1, 257)]
    for lower, upper, take in ((257, 4096, 360), (4096, 16384, 768),
                               (16384, 262144, 900), (262144, 1048576, 900),
                               (1048576, sym.N + 1, 1200)):
        pieces.append(rng.choice(np.arange(lower, upper), take, replace=False))
    return np.unique(np.r_[tuple(pieces)]).astype(np.uint32)


def delayed(rows, wire, use_quadratics):
    xs = panel()
    one = (1 << len(xs)) - 1
    parsed = list(map(parse, rows))
    hits = []
    counts = Counter()
    state = State.initial(xs)
    end = next(i for i in range(START,len(rows)) if f"q{wire}" in rows[i].split())
    if end < LAST_SAFE_CUT:
        raise AssertionError(f"wire q{wire} unexpectedly used early, at {end}")
    target = None
    for cut, instruction in enumerate(parsed[:end + 1]):
        if cut == START:
            target = state.q[wire]
        if cut >= START and len(state.stack) == 1 and (cut in (START, end, STOP)
                or parsed[cut - 1].op in ("CCX", "CSWAP", "HMR", "POP_CONDITION")):
            columns = [one] + [state.q[i] for i in range(36) if i != wire]
            assert target == state.q[wire] and target not in (0, one)
            counts["observed_cuts"] += 1
            for complement in (False, True):
                factors = fit_product(columns, one ^ target if complement else target, one)
                if factors is not None:
                    hits.append({"cut": cut, "complement": complement, "factors": factors,
                                 "method": "conjunction", "products": max(0, len(factors) - 1)})
            if use_quadratics:
                rank, formula, products = rank_cost(columns, target)
                counts[f"quadratic_dimension_{rank}"] += 1
                if formula is not None:
                    hits.append({"cut": cut, "method": "quadratic", "formula": formula, "products": products})
        state.step(instruction, one, {}, track_phase=False)
    return {"wire": wire, "inputs_on_panel": len(xs), "first_consumer": end,
            "screen_counts": counts, "matches": hits}


def turnaround(rows):
    positions=(16205,16222,16224,16248,16271,16286)
    s=sym.State()
    index=0
    reports=[]
    for cut in positions:
        s.apply(rows[index:cut])
        index=cut
        assert all(not v or v.keys()=={frozenset()} for v in s.q)
        values=[v.get(frozenset(),0) for v in s.q]
        M,_=algebra.basis([sym.ALL,*values])
        reports.append({"cut":cut, "affine_rank_with_constant":len(M),
                        "clean_wires":[i for i,v in enumerate(values) if not v]})
    return {"all_inputs":sym.N,"measurement_independent":True,"cutpoints":reports}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--wire", type=int, choices=SPECTATORS)
    cli.add_argument("--quadratic", action="store_true")
    cli.add_argument("--turnaround",action="store_true")
    args = cli.parse_args()
    _, rows = tape(FLEX / "flex36.kmb", FLEX_SHA)
    if args.turnaround:
        report = turnaround(rows)
        print(report,flush=True)
    elif args.wire is None:
        report = {"exact_inputs": sym.N, "packing": full_packing(rows)}
        print(report, flush=True)
    else:
        report = delayed(rows, args.wire, args.quadratic)
        print("wire", args.wire, "cuts", report["screen_counts"]["observed_cuts"], "hits", len(report["matches"]), flush=True)
        print(sorted(report["matches"], key=lambda h: h["products"])[:10], flush=True)
    args.receipt.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
