"""Search shared first-layer products with dual cuts over all second-factor forms."""
import argparse
import ctypes
import json
from pathlib import Path
from random import Random
from time import perf_counter

import numpy as np
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

from cover import load_chart
from quotient_solver import LinearBasis, bits, reduce_against

HERE = Path(__file__).resolve().parent


def from_words(words):
    return int.from_bytes(words.tobytes(),"little")


def select(rows, live_words, handle_words, budget, seconds):
    # The exported labelled rows form D2 plus a 24-dimensional target section.
    # Reinsert the labelled vectors as 24 independent goals.
    live = [from_words(words) for words in live_words]
    handles = [from_words(words) for words in handle_words]
    base = LinearBasis()
    goal = []
    for row in rows:
        vector = from_words(row["value"])
        if row["label"]:
            goal.append(vector)
        else:
            base.add(vector)
    assert len(goal) == 24
    masked_live = np.zeros(live_words.shape,dtype=np.uint64)
    indicator = np.zeros(len(handles),dtype=np.uint8)
    library = ctypes.CDLL(str(HERE/"cover_core.dll"))
    support = library.support
    support.argtypes = [ctypes.c_void_p]*3+[ctypes.c_int]*2
    support.restype = None
    formula = CardEnc.equals(list(range(1,len(handles)+1)), bound=budget, encoding=EncType.seqcounter)
    start = perf_counter()
    rng = Random(12349)
    known = set()
    iterations = 0
    with Solver(name="cadical195",bootstrap_with=formula.clauses) as solver:
        while True:
            if perf_counter()-start > seconds:
                return dict(status="timeout",iterations=iterations,clauses=len(known))
            if not solver.solve():
                return dict(status="unsat",iterations=iterations,clauses=len(known))
            selected = [i-1 for i in solver.get_model() if 1 <= i <= len(handles)]
            admissible = LinearBasis()
            admissible.rows = base.rows.copy()
            for index in selected:
                h = handles[index]
                for v in live:
                    admissible.add(h&v)
            p = admissible.echelon()
            missing = 0
            for g in goal:
                remainder, _ = reduce_against(p,g)
                missing |= remainder
            if not missing:
                return dict(status="feasible relaxation",iterations=iterations,clauses=len(known),
                            selected=selected)
            missing_bits = list(bits(missing))
            for k in rng.sample(missing_bits, min(24,len(missing_bits))):
                dual = 1 << k
                for pivot, value, _ in reversed(p):
                    if (value & dual).bit_count()&1:
                        dual ^= pivot
                assert any((g&dual).bit_count()&1 for g in goal)
                dual_words = np.frombuffer(dual.to_bytes(live_words.shape[1]*8,"little"),dtype="<u8")
                np.bitwise_and(live_words,dual_words,out=masked_live)
                support(masked_live.ctypes.data,handle_words.ctypes.data,indicator.ctypes.data,
                        len(live),len(handles))
                assert not any(indicator[i] for i in selected)
                clause = tuple(map(int,np.flatnonzero(indicator)+1))
                if clause not in known:
                    solver.add_clause(clause)
                    known.add(clause)
            iterations += 1
            if iterations % 10 == 0:
                print(dict(iterations=iterations,clauses=len(known),elapsed=perf_counter()-start),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family",choices=("basis","atoms"),default="basis")
    parser.add_argument("--budget",type=int,default=7)
    parser.add_argument("--seconds",type=float,default=90)
    opts = parser.parse_args()
    name = f"chart-{opts.family}-quadratic"
    rows,live,handles = load_chart(HERE / f"{name}.bin")
    meta=json.loads((HERE/f"{name}.json").read_text())
    # Exclude old handles that were only included as comparisons.
    available = [i for i,masks in enumerate(meta["handle_masks"]) if masks]
    handles = np.ascontiguousarray(handles[available])
    report=select(rows,live,handles,opts.budget,opts.seconds)
    report.update(candidates=len(available),budget=opts.budget,family=opts.family,
                  model="free all D2 and each chosen one-CCX handle times all V")
    if "selected" in report:
        report["selected"]=[available[i] for i in report["selected"]]
    (HERE/f"candidate-sat-{opts.family}-{opts.budget}.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report,flush=True)


if __name__=="__main__":
    main()
