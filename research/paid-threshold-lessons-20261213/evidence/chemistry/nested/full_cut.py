"""Expand the writable output space to the entire exact causal cut."""
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from random import Random

from cache_to_exit import OUT, load, make_chart, trace_skeleton
from common_frame import effect_columns, kernel_forms
from quotient_solver import LinearBasis, bits, reduce_against


HERE = Path(__file__).resolve().parent


def expanded_bundle():
    bundle = load()
    frame = bundle["frame"]
    width = frame["width"]
    physical_data = bundle["data"]
    data_mask = sum(1 << q for q in physical_data)
    effects = effect_columns(bundle["ops"], width, frame["anchor"], bundle["term_positions"])
    outside = LinearBasis()
    feasible = []
    for q, effect in enumerate(effects):
        # A dependency of the non-data effect columns is an allowed injection.
        injection = outside.add(effect & ~data_mask, 1 << q)
        if injection:
            image = 0
            for j in bits(injection):
                image ^= effects[j]
            assert not image & ~data_mask
            command = sum(1 << index for index, j in enumerate(physical_data) if image >> j & 1)
            if command:
                feasible.append((command, injection))
    columns = bundle["target_columns"].copy()
    placements = bundle["output_placements"].copy()
    bank_span = LinearBasis()
    for i, column in enumerate(columns):
        assert bank_span.add(column, 1 << i) is None
    old_width = bank_span.rank()
    for column, injection in feasible:
        if bank_span.add(column, 1 << len(columns)) is None:
            columns.append(column)
            placements.append(injection)
    controls = kernel_forms(placements,width)
    current = dict(bundle, target_columns=columns, output_placements=placements,
                   new_free=controls, old_output_span=old_width,
                   exit_basis=bank_span.echelon())
    return current


def rank(masks):
    basis = LinearBasis()
    for value in masks:
        basis.add(value)
    return basis.rank()


def coordinates(bundle, physical_words):
    words = physical_words.copy()
    goals = [0] * len(bundle["target_columns"])
    for pivot, form, mask in bundle["exit_basis"]:
        value = words[pivot.bit_length()-1]
        for q in bits(form):
            words[q] ^= value
        for q in bits(mask):
            goals[q] ^= value
    return goals, words


def analyze_cut(bundle, original_exit, omitted, chart_required=False):
    incoming, result, phase = trace_skeleton(bundle, omitted)
    frame = bundle["frame"]
    free, live, masks, factors = make_chart(bundle, incoming)
    wanted = [original_exit[i] ^ result[i] for i in bundle["data"]]
    retained = [left & right for left, right in factors]
    for terminal, value in zip(frame["terminals"], retained):
        for i in bits(terminal["direction"]):
            wanted[i] ^= value
    goals, remainder = coordinates(bundle, wanted)
    result_info = dict(
        omitted=list(omitted), cached=len(omitted), affine_rank=len(live),
        correction_rank=rank(goals), outside_rank=rank(remainder),
        changed_work=[i for i, value in enumerate(result)
                      if i not in bundle["data"] and value != original_exit[i]],
        uncleared_coins=[key for key, value in phase.items() if value],
    )
    if chart_required:
        for a, b in combinations(live, 2):
            free.add(a & b)
        q = free.echelon()
        result_info.update(quadratic_rank=free.rank(),
                           beyond_quadratic_rank=rank(reduce_against(q, v)[0] for v in goals))
    return result_info


def main():
    bundle = expanded_bundle()
    _, baseline_exit, _ = trace_skeleton(bundle, ())
    old = bundle["frame"]["terminals"]
    for term in old:
        f = term["f"] & term["g"]
        for q in bits(term["direction"]):
            baseline_exit[bundle["data"][q]] ^= f
    baseline = analyze_cut(bundle, baseline_exit, ())
    assert baseline["correction_rank"] == baseline["outside_rank"] == 0
    singles = [analyze_cut(bundle, baseline_exit, (gate,)) for gate in bundle["cache"]]
    safe = [x["omitted"][0] for x in singles if not x["outside_rank"] and not x["changed_work"]]
    counts = Counter((x["outside_rank"], len(x["changed_work"])) for x in singles)
    print(dict(old_output_rank=bundle["old_output_span"], new_output_rank=len(bundle["target_columns"]),
               individual_cache_options=len(safe),
               single_result_classes=sorted((a,b,c) for (a,b),c in counts.items())), flush=True)
    record = json.loads((OUT / "cohort-receipt.json").read_text())[0]["removed"]
    assert set(record) <= set(safe)
    cohorts = {tuple(safe), tuple(sorted(record)), tuple(sorted(set(safe)-set(record)))}
    rng = Random(28132)
    for count in (8, 12, 16, 20, 24, 32, 40, 48, 64):
        if count <= len(safe):
            cohorts.add(tuple(safe[:count]))
            cohorts.add(tuple(safe[-count:]))
            for _ in range(6):
                cohorts.add(tuple(sorted(rng.sample(safe,count))))
    results = [analyze_cut(bundle,baseline_exit,cohort,True) for cohort in sorted(cohorts,key=lambda c:(len(c),c))]
    exact = [x for x in results if not (x["outside_rank"] or x["changed_work"] or x["beyond_quadratic_rank"])]
    least_deficit = sorted(exact,key=lambda x:(x["correction_rank"]-x["cached"], x["cached"]))
    details = dict(old_output_rank=bundle["old_output_span"], new_output_rank=len(bundle["target_columns"]),
                   singles=singles, legal_single_cache_operations=safe, cohorts=results,
                   best_quadratic=least_deficit[:10])
    (HERE / "full-cut.json").write_text(json.dumps(details,indent=2)+"\n")
    print(dict(cohorts=len(results), quadratic_cohorts=len(exact),
               best=[dict(k=x["cached"], r=x["correction_rank"]) for x in least_deficit[:10]]),flush=True)


if __name__ == "__main__":
    main()
