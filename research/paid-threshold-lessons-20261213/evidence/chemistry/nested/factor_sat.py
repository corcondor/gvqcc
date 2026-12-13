"""Constrained affine-factor synthesis on the support of each viable control."""
import argparse
from collections import Counter
import json
from pathlib import Path
from random import Random

from pysat.formula import IDPool
from pysat.solvers import Solver

from cache_to_exit import OUT, analyze, load, trace_skeleton
from quotient_solver import LinearBasis, bits, xor_values
from resynthesize import atom_pool

HERE = Path(__file__).resolve().parent


def kernels(ambient, target_start, outside):
    linear = LinearBasis()
    restricted_functions, target_labels = [], []
    for index, value in enumerate(ambient):
        relation = linear.add(value & outside, 1 << index)
        if relation is not None:
            restricted_functions.append(xor_values(ambient, relation))
            target_labels.append(relation >> target_start)
    return restricted_functions, target_labels


def synthesize(live, functions, target_labels, support, rounds, conflicts):
    random = Random(517)
    rows = {}
    for row in bits(support):
        live_code = sum(1 << i for i, value in enumerate(live) if (value >> row)&1)
        func_code = sum(1 << i for i, value in enumerate(functions) if (value >> row)&1)
        rows[(live_code,func_code)] = row
    rows = list(rows.values())
    random.shuffle(rows)
    pool = IDPool()
    aff_b = [pool.id(("b",i)) for i in range(len(live))]
    aff_c = [pool.id(("c",i)) for i in range(len(live))]
    out = [pool.id(("out",i)) for i in range(len(functions))]
    cache = {}
    admitted = set()
    with Solver(name="cadical195") as solver:
        zero = pool.id("zero")
        solver.add_clause([-zero])

        def parity(indices, family, category):
            cache_key = (category,indices)
            if cache_key in cache:
                return cache[cache_key]
            z = zero
            for i in bits(indices):
                x = family[i]
                if z == zero:
                    z = x
                    continue
                y = pool.id()
                solver.add_clause([-z,-x,-y])
                solver.add_clause([z,x,-y])
                solver.add_clause([z,-x,y])
                solver.add_clause([-z,x,y])
                z = y
            cache[cache_key] = z
            return z

        solver.add_clause([parity(sum(1 << j for j, image in enumerate(target_labels)
                                      if (image>>d)&1),out,"out")
                           for d in range(max(target_labels,default=0).bit_length())])

        def add(rows_to_add):
            for row in rows_to_add:
                if row in admitted:
                    continue
                admitted.add(row)
                aff = sum(1 << i for i,x in enumerate(live) if (x>>row)&1)
                fit = sum(1 << i for i,x in enumerate(functions) if (x>>row)&1)
                b = parity(aff,aff_b,"b")
                c = parity(aff,aff_c,"c")
                y = parity(fit,out,"out")
                solver.add_clause([-y,b])
                solver.add_clause([-y,c])
                solver.add_clause([y,-b,-c])

        add(rows[:72])
        for iteration in range(rounds):
            solver.conf_budget(conflicts)
            feasible = solver.solve_limited()
            if feasible is False:
                return dict(status="unsat",rows_added=len(admitted),rounds=iteration)
            if feasible is None:
                return dict(status="conflict-budget",rows_added=len(admitted),rounds=iteration)
            present = set(solver.get_model())
            bmask = sum(1 << i for i,v in enumerate(aff_b) if v in present)
            cmask = sum(1 << i for i,v in enumerate(aff_c) if v in present)
            gmask = sum(1 << i for i,v in enumerate(out) if v in present)
            actual = xor_values(live,bmask)&xor_values(live,cmask)&support
            required = xor_values(functions,gmask)
            assert required & ~support == 0
            if actual == required:
                return dict(status="verified",rows_added=len(admitted),rounds=iteration,
                            b=bmask,c=cmask,target=xor_values(target_labels,gmask))
            mismatch = list(bits(actual ^ required))
            add(random.sample(mismatch,min(52,len(mismatch))))
    return dict(status="round-budget",rows_added=len(admitted),rounds=rounds)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds",type=int,default=16)
    parser.add_argument("--conflicts",type=int,default=10000)
    parser.add_argument("--only",type=int)
    opts=parser.parse_args()
    bundle = load()
    frame = bundle["frame"]
    omitted = json.loads((OUT / "cohort-receipt.json").read_text())[0]["removed"]
    _, baseline_exit, _ = trace_skeleton(bundle, ())
    products = [term["f"] & term["g"] for term in frame["terminals"]]
    chart = analyze(bundle, baseline_exit, products, omitted, True)
    live = chart["free_values"]
    retained = [a & b for a, b in chart["factors"]]
    base = live + retained
    one = frame["all_rows"]
    searched = []
    prefilter = Counter()
    for value, mask in atom_pool(frame, chart):
        for truth, form in ((value,mask),(value^one,mask^(1<<frame["width"]))):
            functions, labels = kernels(base+chart["goals"],len(base),one^truth)
            target_rank = LinearBasis()
            for label in labels:
                target_rank.add(label)
            dim = target_rank.rank()
            prefilter[dim] += 1
            if dim == 0:
                continue
            if opts.only is not None and len(searched) != opts.only:
                searched.append(dict(status="deferred"))
                continue
            result = synthesize(live,functions,labels,truth,opts.rounds,opts.conflicts)
            result.update(support_rows=truth.bit_count(),control_mask=form,
                          space_dimension=len(functions), target_rank=dim)
            if result["status"] == "verified":
                result.update(first_right=xor_values(chart["free_masks"],result["b"]),
                              second_right=xor_values(chart["free_masks"],result["c"]))
            searched.append(result)
            print(result,flush=True)
    extra="" if opts.only is None else f"-{opts.only}"
    (HERE/f"factor-sat{extra}.json").write_text(json.dumps(dict(prefilter=dict(prefilter),
                                     controls=searched),indent=2)+"\n")


if __name__=="__main__":
    main()
