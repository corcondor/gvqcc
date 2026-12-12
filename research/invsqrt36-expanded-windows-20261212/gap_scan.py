"""Search inactive data intervals spanning multiple accumulation rows.

The extra work wire must be returned to its original value before the next
consumer. A single equal-word collision at release rules out all deterministic
restoration with this fixed set of remaining wires. Surviving cases are tested
for a conjunction and for quadratic restoration at each sampled later basis.
"""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import json
from pathlib import Path
import re

import csa_search as gf

import numpy as np

from borrow_schedule import ranges
from build_csa import FLEX, FLEX_SHA, tape
from inv_guard import audit
from native_kmb import NativeKMB
from spectator import State, START, STOP, fit_product, panel, parse, rank_cost


def gaps(rows, checkpoints, lower, upper, minimum_rows):
    reads = defaultdict(list)
    for i, row in enumerate(rows[:upper]):
        for wire in set(map(int, re.findall(r"\bq(\d+)\b", row))):
            reads[wire].append(i)
    top = set()
    level = 0
    for i, row in enumerate(rows[:upper+1]):
        if level == 0:
            top.add(i)
        if row.startswith("PUSH_CONDITION"):
            level += 1
        elif row == "POP_CONDITION":
            level -= 1
    tops = sorted(top)
    to_consider = []
    for wire in range(36):
        refs = [-1, *reads[wire], upper]
        for last, future in zip(refs, refs[1:]):
            earliest = max(lower,last+1)
            if earliest >= future or earliest >= STOP or future <= START:
                continue
            start = tops[bisect_left(tops,earliest)]
            end = tops[bisect_right(tops,future)-1]
            included = [j for j,(a,b,c) in enumerate(checkpoints) if start<=a and c<end]
            if len(included) >= minimum_rows:
                to_consider.append((wire,start,end,included))
    return sorted(to_consider, key=lambda p:(-len(p[3]),p[1],p[0]))


def collisions(V, xs, wire):
    words = np.zeros(len(xs), dtype=np.uint64)
    values = []
    for j, v in enumerate(V):
        bits = np.unpackbits(np.frombuffer(v.to_bytes((len(xs)+7)//8, "little"), dtype=np.uint8),
                             bitorder="little")[:len(xs)]
        if j == wire:
            values = bits
        else:
            words |= bits.astype(np.uint64) << j
    order = np.argsort(words)
    result = np.flatnonzero((words[order][:-1] == words[order][1:]) & (values[order][:-1] != values[order][1:]))
    if len(result):
        at = result[0]
        return [int(xs[order[at]]), int(xs[order[at+1]])]
    return None


def screen(rows, actual_gaps, checkpoints, minimum_rows):
    domain = panel()
    full = (1 << len(domain)) - 1
    state = State.initial(domain)
    targets = {}
    starts = defaultdict(list)
    found = []
    reports = [{"wire":w,"start":a,"end":b,"eligible_rows":[j+1 for j in ids],"checks":0,
                "affine_fits":0,"quadratic_fits":0,"product_fits":0}
               for w,a,b,ids in actual_gaps]
    for j,(_,start,_,_) in enumerate(actual_gaps):
        starts[start].append(j)
    start_of_observation = min(starts)
    end_of_observation = max(end for _,_,end,_ in actual_gaps)
    parsed = list(map(parse,rows[:end_of_observation+1]))

    for i, gate in enumerate(parsed):
        for j in starts.get(i,()):
            wire, a, b, ids = actual_gaps[j]
            reports[j]["collision_x"] = collisions(state.q,domain,wire)
            if reports[j]["collision_x"] is None:
                targets[j] = state.q[wire]
        if i >= start_of_observation and len(state.stack)==1 and (i == end_of_observation
            or parsed[i-1].op in ("CCX","CSWAP","HMR","POP_CONDITION")
            or any(i == b for _,_,b,_ in actual_gaps)):
            for j, target in list(targets.items()):
                wire,a,b,ids=actual_gaps[j]
                if i > b:
                    del targets[j]
                    continue
                completed = sum(i > checkpoints[k][2] for k in ids)
                if completed < minimum_rows:
                    continue
                assert state.q[wire]==target
                packed=[full]+[v for k,v in enumerate(state.q) if k!=wire]
                reports[j]["checks"] += 1
                if completed == 1:
                    affine,_ = gf.basis(packed)
                    formula=gf.solve(affine,target)
                    if formula is not None:
                        reports[j]["affine_fits"] += 1
                        found.append({"gap":j,"recover":i,"kind":"affine","recipe":formula,
                                      "proposed_products":0,"gross_saved":0.75})
                    continue
                _, recipe, cost=rank_cost(packed,target)
                if recipe is not None:
                    reports[j]["quadratic_fits"] += 1
                for f in (0,1):
                    k=fit_product(packed,target^(full if f else 0),full)
                    if k is not None:
                        reports[j]["product_fits"] += 1
                    if k is not None and max(0,len(k)-1) < 0.75*completed:
                        found.append({"gap":j,"recover":i,"kind":"conjunction","cols":k,"complement":f,
                                      "proposed_products":max(0,len(k)-1),"gross_saved":0.75*completed})
                if recipe is not None and cost < 0.75*completed:
                    found.append({"gap":j,"recover":i,"kind":"quadratic","recipe":recipe,
                                  "proposed_products":cost,"gross_saved":0.75*completed})
        state.step(gate,full,{},track_phase=False)
    print("gaps",len(actual_gaps),"release collisions",sum(bool(t["collision_x"]) for t in reports),
          "recovery checks",sum(t["checks"] for t in reports),
          "fits by type",[sum(t[k] for t in reports) for k in ("affine_fits","quadratic_fits","product_fits")],
          "sample matches",len(found),flush=True)
    if found:
        print(sorted(found,key=lambda h:h["proposed_products"]-h["gross_saved"])[:8],flush=True)
    return {"panel_inputs":len(domain),"minimum_rows":minimum_rows,"reports":reports,"sample_matches":found}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",required=True,type=Path)
    cli.add_argument("--minimum-rows",type=int,choices=(1,2,3),default=3)
    args=cli.parse_args()
    file=FLEX/"flex36.kmb"
    _,rows=tape(file,FLEX_SHA)
    bdd,guards,*_=audit(NativeKMB.read(file))
    checkpoints=ranges(rows,guards,bdd)
    items=gaps(rows,checkpoints,lower=START,upper=19386,minimum_rows=args.minimum_rows)
    report=screen(rows,items,checkpoints,args.minimum_rows)
    args.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
