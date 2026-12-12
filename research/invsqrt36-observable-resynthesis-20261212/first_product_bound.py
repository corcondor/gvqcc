"""Lower-bound swap windows without fixing their reversible wire basis."""

import argparse
from collections import Counter
import json
from pathlib import Path

from affine_screen import PARENT, PARENT_SHA
from circuit import add, parse, replay, run, sample, solve, tape
from controlled_linear import forms_from_mask
from exit_span import residue, space
from quadratic_factor import completion

WINDOWS = [(19360,19376), (19391,19407), (19424,19450), (19431,19457),
           (19437,19463), (19483,19509), (19490,19516), (19496,19522)]


def extend(columns, values, full, first_masks, sat_ms):
    """Follow all independent output cosets, keeping every previous signal."""
    audit = []
    uncertain = False

    def explore(state, span, order):
        nonlocal uncertain
        if len(span) == 1 << len(values):
            return order
        tested = set()
        for m in first_masks if not order else range(1,1<<len(values)):
            representative = min(m ^ k for k in span)
            if not representative or representative in tested:
                continue
            tested.add(representative)
            target = forms_from_mask(values,representative)
            counts = Counter()
            if order:
                factored = completion(target,state,0,full,counts,max_sat_ms=sat_ms)
            else:
                factored = True
            ruled_out = any(counts[k] for k in ("quadratic_inconsistent","rank_two_exhausted","sat_unsat"))
            outcome = "excluded" if ruled_out else "sample_fit" if factored else "unresolved"
            audit.append({"prior":order,"next":representative,"result":outcome,"solver":counts})
            if not factored:
                uncertain |= not ruled_out
                continue
            slot = next((i for i,v in enumerate(state)
                         if solve(space(state[:i]+[0]+state[i+1:],full),v) is not None),None)
            if slot is None:
                uncertain = True
                continue
            advanced = state.copy()
            advanced[slot] = target
            result = explore(advanced, span | {k ^ representative for k in span}, order+[representative])
            if result is not None:
                return result
        return None

    orders = explore(columns,{0},[])
    return {"status":"sample_fit" if orders else "unresolved" if uncertain else "excluded",
            "order":orders, "operations":audit}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--sat-ms",type=int,default=2200)
    cli.add_argument("--extend",action="store_true",help="test subsequent products after the first")
    args=cli.parse_args()
    _,rows=tape(PARENT,PARENT_SHA)
    ops=[parse(row) for row in rows]
    xs=sample(4096,seed=19360)
    full=(1<<len(xs))-1
    states=replay(ops,xs,{a for a,_ in WINDOWS})
    bounds=[]
    for a,b in WINDOWS:
        head=states[a]
        tail=run(ops,a,b,head,full).q
        affine=space(head.q,full)
        quotient={}
        values=[]
        for out in tail:
            if add(quotient,residue(affine,out)):
                values.append(out)
        lower = len(values)
        cases = {}
        for m in range(1,1<<lower):
            counts=Counter()
            # Direction 0 relaxes the physical invariance required for a
            # reversible target update. The def-use condition is only
            # that this product lies in the input+output function space.
            product=completion(forms_from_mask(values,m),head.q,0,full,counts,
                               scan_nullity=10,max_sat_ms=args.sat_ms)
            inconsistent=any(counts[k] for k in ("quadratic_inconsistent","rank_two_exhausted","sat_unsat"))
            cases[str(m)]={"result":"excluded" if inconsistent else "sample_fit" if product else "unresolved",
                      "solver":counts}
        strengthened=all(c["result"]=="excluded" for c in cases.values())
        finding = {}
        if args.extend and not strengthened:
            first = [int(m) for m,c in cases.items() if c["result"]=="sample_fit"]
            extension = extend(head.q,values,full,first,args.sat_ms)
            finding["relaxed_schedule"] = extension
            strengthened = extension["status"]=="excluded" and all(
                c["result"]!="unresolved" for c in cases.values())
        windows_paid=sum(op.op=="CSWAP" or op.op=="CCX" for op in ops[a:b])
        bounds.append(dict(window=[a,b],parent_paid=windows_paid,output_rank=lower,
                           lower_bound=lower+strengthened,first_product_cases=cases,**finding))
        print(a,b,lower,"->",lower+strengthened,Counter(c["result"] for c in cases.values()),flush=True)
    args.receipt.write_text(json.dumps({"parent_sha256":PARENT_SHA,"sample_inputs":len(xs), "fixed_history":"all zero",
                                        "windows":bounds},indent=2)+"\n",encoding="utf-8", newline="\n")


if __name__=="__main__":
    main()
