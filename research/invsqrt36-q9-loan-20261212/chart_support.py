"""Find small coordinate charts for the latent q9 value from full paired input words."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import z3

TARGET = 1 << 9
COARSE = [7, 23, 26, 8, 20, 1, 16, 18, 21, 27, 34, 35, 13, 17, 28, 12, 33, 10, 5, 6, 11]


def conflicts(left, right, mask):
    sorted_left = np.argsort(left & mask, kind="stable")
    sorted_right = np.argsort(right & mask, kind="stable")
    l = left[sorted_left]
    r = right[sorted_right]
    lx = l & mask
    rx = r & mask
    il = np.flatnonzero(np.r_[True, lx[1:] != lx[:-1]])
    ir = np.flatnonzero(np.r_[True, rx[1:] != rx[:-1]])
    common, a, b = np.intersect1d(lx[il], rx[ir], assume_unique=True, return_indices=True)
    return len(il) + len(ir) - len(common), l[il[a]] ^ r[ir[b]]


def solve(w, cap, limit):
    type1 = (w & TARGET) != 0
    left, right = np.unique(w[~type1]), np.unique(w[type1])
    adjacent = np.unique((w[1:] ^ w[:-1])[type1[1:] != type1[:-1]]) ^ TARGET
    active = [q for q in range(36) if q != 9 and np.any(w & (1 << q))]
    clauses = {int(x) for x in adjacent}
    for s in (COARSE[:11], COARSE[:15], COARSE[:19], COARSE):
        n, d = conflicts(left, right, sum(1 << q for q in s))
        print("coarse",s,"words",n,"mismatches",len(d),flush=True)
        clauses.update(int(x) ^ TARGET for x in d[:1000])
    variables={q:z3.Bool("x"+str(q)) for q in active}
    solver=z3.Solver()
    solver.set("timeout", limit)
    added=set()

    def push(values):
        for m in values:
            if m not in added:
                if not m:
                    raise ValueError("irrecoverable coordinate")
                solver.add(z3.Or([variables[q] for q in active if m >> q & 1]))
                added.add(m)

    push(clauses)
    summary={"left_distinct":len(left), "right_distinct":len(right), "adjacent_counterexample_masks":len(adjacent)}
    entries=[]
    for size in range(1,cap+1):
        hypothesis=z3.AtMost(*variables.values(),size)
        stage=[]
        while True:
            decision=solver.check(hypothesis)
            if decision!=z3.sat:
                print(size,decision,len(added),flush=True)
                entries.append({"wires_allowed":size,"result":str(decision),"passes":stage,
                                "counterexample_constraints":len(added)})
                break
            model=solver.model()
            qs=[q for q in active if z3.is_true(model[variables[q]])]
            mask=sum(1<<q for q in qs)
            n, d = conflicts(left,right,mask)
            stage.append({"wires":qs,"words":n,"ambiguous_words":len(d)})
            if not len(d):
                print("FOUND",qs,n,flush=True)
                entries.append({"wires_allowed":size,"result":"found","passes":stage,
                                "counterexample_constraints":len(added)})
                summary["search"]=entries
                return summary
            push({int(x)^TARGET for x in d[:128]})
            print(size,"try",len(stage),"wires",qs,"ambiguity",len(d),flush=True)
    summary["search"]=entries
    return summary


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("array",type=Path)
    cli.add_argument("--cap",type=int,default=17)
    cli.add_argument("--timeout",type=int,default=12000)
    args=cli.parse_args()
    result=solve(np.load(args.array),args.cap,args.timeout)
    args.array.with_suffix(".support.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
