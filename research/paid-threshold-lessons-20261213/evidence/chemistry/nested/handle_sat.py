"""Certify the cache-selection budget with exact dual cuts on output coverage."""
import argparse
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter

from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

from cache_to_exit import OUT, analyze, load, trace_skeleton
from quotient_solver import LinearBasis, bits, reduce_against


HERE = Path(__file__).resolve().parent


def coordinates():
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
    handles = [value for value in chart["phase"].values() if value]
    goals = [reduce_against(base, goal)[0] for goal in chart["goals"]]
    cols = [[reduce_against(base, value & k)[0] for k in live] for value in handles]
    mixed = [(i, j, reduce_against(base, a & b)[0])
             for (i, a), (j, b) in combinations(enumerate(handles), 2)]
    ambient = LinearBasis()
    for family in cols:
        for value in family:
            ambient.add(value, 1 << ambient.rank())
    for _, _, value in mixed:
        ambient.add(value, 1 << ambient.rank())
    return ([ambient.coordinates(goal) for goal in goals],
            [[ambient.coordinates(value) for value in family if value] for family in cols],
            [(i, j, ambient.coordinates(value)) for i,j,value in mixed if value])


def select(goal_codes, column_codes, pair_codes, budget, maximum_seconds):
    handles = len(column_codes)
    all_pairs = {(i,j):handles+1+k for k,(i,j,_) in enumerate(pair_codes)}
    last_id = handles + len(pair_codes)
    formula = CardEnc.atmost(list(range(1, handles+1)), bound=budget,
                            top_id=last_id, encoding=EncType.seqcounter)
    for (i,j), variable in all_pairs.items():
        formula.clauses.extend(([-variable,i+1],[-variable,j+1],[variable,-i-1,-j-1]))
    start = perf_counter()
    known = set()
    iterations = 0
    with Solver(name="cadical195", bootstrap_with=formula.clauses) as solver:
        while True:
            if perf_counter()-start > maximum_seconds:
                return "timeout", [], iterations, len(known)
            if not solver.solve():
                return "unsat", [], iterations, len(known)
            selected = {u-1 for u in solver.get_model() if 0<u<=handles}
            admitted = LinearBasis()
            for i in selected:
                for value in column_codes[i]:
                    admitted.add(value)
            for i,j,value in pair_codes:
                if i in selected and j in selected:
                    admitted.add(value)
            p = admitted.echelon()
            remainder = 0
            for goal in goal_codes:
                residue, _ = reduce_against(p,goal)
                remainder |= residue
            if not remainder:
                return "feasible relaxation", sorted(selected), iterations, len(known)
            for k in bits(remainder):
                dual = 1 << k
                for pivot, value, _ in reversed(p):
                    if (value & dual).bit_count() & 1:
                        dual ^= pivot
                assert any((dual & goal).bit_count() & 1 for goal in goal_codes)
                clause = tuple([i+1 for i, vals in enumerate(column_codes)
                                if any((dual & v).bit_count() & 1 for v in vals)]
                               + [all_pairs[i,j] for i,j,v in pair_codes if (dual & v).bit_count() & 1])
                assert all(i-1 not in selected for i in clause if i <= handles)
                if clause not in known:
                    solver.add_clause(clause)
                    known.add(clause)
            iterations += 1
            if iterations % 20 == 0:
                print(dict(iterations=iterations, clauses=len(known), elapsed=perf_counter()-start),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget",type=int,default=7)
    parser.add_argument("--seconds",type=float,default=90)
    opts = parser.parse_args()
    goals, cols, mixed = coordinates()
    assert all(x is not None for x in goals)
    status, chosen, iterations, clauses = select(goals, cols, mixed, opts.budget, opts.seconds)
    report = dict(budget=opts.budget,status=status, selected=chosen, iterations=iterations,
                  exact_dual_clauses=clauses, candidate_handles=len(cols),
                  mixed_columns=len(mixed), desired_directions=len(goals),
                  model="old-handle subset, free arbitrary quadratics of selected handles and live controls")
    (HERE / f"sat-{opts.budget}-receipt.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report,flush=True)


if __name__ == "__main__":
    main()
