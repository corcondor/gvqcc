"""Certify forced handle presence using unrestricted quadratic output combinations."""
from itertools import combinations
import json
from pathlib import Path
from random import Random

from cache_to_exit import OUT, analyze, load, trace_skeleton
from quotient_solver import LinearBasis, reduce_against

HERE = Path(__file__).resolve().parent


def test(goal_set, column_sets, mixed, omitted_handle):
    feasible = LinearBasis()
    for index, values in enumerate(column_sets):
        if index != omitted_handle:
            for value in values:
                feasible.add(value)
    for i, j, value in mixed:
        if i != omitted_handle and j != omitted_handle:
            feasible.add(value)
    rank = feasible.rank()
    for value in goal_set:
        feasible.add(value)
    return feasible.rank() - rank


def find_small_cover(goals, cols, mixed, tries):
    """Start from a jointly covering set, then remove redundant handles."""
    ambient = LinearBasis()
    for family in cols:
        for value in family:
            ambient.add(value, 1 << ambient.rank())
    for _, _, value in mixed:
        ambient.add(value, 1 << ambient.rank())
    for goal in goals:
        assert ambient.coordinates(goal) is not None
    goal_codes = [ambient.coordinates(goal) for goal in goals]
    column_codes = [[ambient.coordinates(value) for value in family if value] for family in cols]
    pair_codes = [(i, j, ambient.coordinates(value)) for i, j, value in mixed if value]
    memo = {}

    def fits(s):
        if s in memo:
            return memo[s]
        basis = LinearBasis()
        for i, family in enumerate(column_codes):
            if s >> i & 1:
                for value in family:
                    basis.add(value)
        for i, j, value in pair_codes:
            if (s >> i & 1) and (s >> j & 1):
                basis.add(value)
        result = all(basis.coordinates(goal) is not None for goal in goal_codes)
        memo[s] = result
        return result

    rng = Random(7432)
    best = (1 << len(cols)) - 1
    histogram = {}
    for trial in range(tries):
        order = list(range(len(cols)))
        rng.shuffle(order)
        current = (1 << len(cols)) - 1
        for i in order:
            without = current ^ (1 << i)
            if fits(without):
                current = without
        size = current.bit_count()
        histogram[size] = histogram.get(size, 0) + 1
        if size < best.bit_count():
            best = current
    return dict(ambient_rank=ambient.rank(), calls=len(memo), trials=tries,
                sizes=histogram, smallest=[i for i in range(len(cols)) if best >> i & 1])


def main():
    bundle = load()
    frame = bundle["frame"]
    omitted = json.loads((OUT / "cohort-receipt.json").read_text())[0]["removed"]
    _, baseline_exit, _ = trace_skeleton(bundle, ())
    products = [term["f"] & term["g"] for term in frame["terminals"]]
    chart = analyze(bundle, baseline_exit, products, omitted, True)
    live = chart["free_values"]
    table = LinearBasis()
    for q in live:
        table.add(q)
    for a, b in combinations(live, 2):
        table.add(a & b)
    base = table.echelon()
    handles = [(key, value) for key, value in chart["phase"].items() if value]
    goals = [reduce_against(base, goal)[0] for goal in chart["goals"]]
    cols = [[reduce_against(base, value & k)[0] for k in live] for _, value in handles]
    mixed = [(i, j, reduce_against(base, a & b)[0])
             for (i, (_, a)), (j, (_, b)) in combinations(enumerate(handles), 2)]
    rows = []
    for mode, terms in (("live_only", []), ("with_other_handles", mixed)):
        assert test(goals, cols, terms, None) == 0
        forced = {}
        for number, (key, _) in enumerate(handles):
            rank = test(goals, cols, terms, number)
            if rank:
                forced[key] = rank
        selection = find_small_cover(goals, cols, terms, 30)
        record = dict(mode=mode, forced=forced, count=len(forced), backwards=selection)
        rows.append(record)
        print(record, flush=True)
    receipt = dict(base_rank=table.rank(), handles=len(handles),
                   all_omitted_cache_operations=omitted, results=rows)
    (HERE / "forced-deletions.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
