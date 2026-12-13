"""Test two handle controls of a single readout gate, modulo quadratics."""
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from cache_to_exit import OUT, analyze, load, trace_skeleton
from quotient_solver import LinearBasis, reduce_against

HERE = Path(__file__).resolve().parent


def exact_transform(base, left, right, handles):
    shared = LinearBasis()
    target_span = LinearBasis()
    for residue, target in left + right:
        witness = shared.add(residue, target)
        if witness is not None:
            target_span.add(witness)
    remainder, target = reduce_against(base, handles)
    coefficient = shared.coordinates(remainder)
    if coefficient is None:
        return target_span.rank(), None
    return target_span.rank(), target ^ coefficient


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
    baseline_rank = table.rank()
    for i, goal in enumerate(chart["goals"]):
        assert table.add(goal, 1 << i) is None
    base = table.echelon()
    handles = [(key, value) for key, value in chart["phase"].items() if value]
    columns = {key: [reduce_against(base, value & k) for k in live] for key, value in handles}
    histogram = Counter()
    solved = []
    for (left, a), (right, b) in combinations(handles, 2):
        dim, intersection = exact_transform(base, columns[left], columns[right], a & b)
        histogram[str(dim)] += 1
        if dim or intersection:
            solved.append(dict(left=left,right=right,affine_coset_dimension=dim,target_code=intersection))
    result = dict(candidate_handles=len(handles), pairs_evaluated=sum(histogram.values()),
                  quotient=f"all quadratics of {len(live)} live functions",
                  removed_operations=omitted, base_rank=baseline_rank,
                  target_size=len(chart["goals"]), linear_coverage_histogram=dict(histogram),
                  nontrivial_pairs=solved)
    (HERE / "cross-handles.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result, flush=True)


if __name__ == "__main__":
    main()
