"""Check the first repair output when the rank bound leaves one or two spare products."""

import argparse
import json
import re

import numpy as np

from pathlib import Path

from common import pinned, sym, write_json
from csa_search import basis, extend
from spectator import panel
from turn_pair import trajectory


def constrained_order(live, required, extra_products):
    """Test if any output direction can appear before the spare products are spent.

    In the Boolean ring, substitute each temporary into a monomial in reverse
    order: one substituted product can increase its degree by at most one.
    The first direction in the target space must use at most 1+extra_products
    products, so be in D_(2+extra_products) of the starting wires.
    """
    available,_=basis(live)
    initial=tuple(v for v,_ in available.values())
    both,_=basis([*live,*required])
    initial_gap=len(both)-len(available)
    evidence=[{"degree":1,"dimension":len(available),"remaining_output_rank":initial_gap}]
    assert initial_gap>0
    for degree in range(2,extra_products+3):
        preceding=tuple(v for v,_ in available.values())
        for a in initial:
            for b in preceding:
                word=a&b
                if extend(available,word,0) is None and extend(both,word,0) is not None:
                    evidence.append({"degree":degree,"dimension_when_hit":len(available),
                                     "remaining_output_rank_at_most":initial_gap-1})
                    return {"status":"first_direction_possible","evidence":evidence}
        evidence.append({"degree":degree,"dimension":len(available),"remaining_output_rank":initial_gap})
        assert len(both)-len(available)==initial_gap
    return {"status":"excluded_before_first_output","evidence":evidence}



def fixed_external(rows, start, end, budget):
    touched={int(w) for w in re.findall(r"\bq(\d+)\b"," ".join(rows[start:end]))}
    retained=[i for i in range(36) if i not in touched]
    s=sym.State()
    s.apply(rows[:start])
    size=sym.N
    words=np.zeros(size,dtype=np.uint32)
    for j,wire in enumerate(retained):
        value=s.q[wire]
        assert not value or value.keys()=={frozenset()}
        bits=np.unpackbits(np.frombuffer(value.get(frozenset(),0).to_bytes((size+7)//8,"little"),
                                         dtype=np.uint8),bitorder="little")[:size]
        words |= bits.astype(np.uint32) << j
    count=np.bincount(words)
    setting=int(count.argmax())
    active=(np.flatnonzero(words==setting)+1).astype(np.uint32)
    if len(active)>budget:
        active=np.sort(np.random.default_rng(264392).choice(active,budget,replace=False))
    return active,{"external_lines":retained,"fixed_word":setting,"class_size":int(count[setting]),
                   "inputs_used":len(active)}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("initial",type=Path)
    cli.add_argument("--receipt",required=True,type=Path)
    cli.add_argument("--fixed-external",type=int,metavar="MAX_INPUTS")
    args=cli.parse_args()
    _,rows=pinned()
    if args.fixed_external:
        xs,scope=fixed_external(rows,16104,16602,args.fixed_external)
    else:
        xs,scope=panel(),None
    full=(1<<len(xs))-1
    raw=json.loads(args.initial.read_text(encoding="utf-8"))
    res=[]
    for plan in raw["checks"]:
        cuts=[e for e in plan["repair_checks"] if e["bound"]=="rank_slack"]
        if not cuts:
            continue
        positions=[e["cut"] for e in cuts]
        T=trajectory(rows,xs,positions,set())
        U=trajectory(rows,xs,positions,set(plan["removed_instructions"]))
        for e in cuts:
            t=e["cut"]
            reduction=constrained_order([full,*U[t]],T[t],e["budget"]-e["rank"])
            item={"window_case":plan["group"],"removed":plan["removed_instructions"],**e,**reduction}
            res.append(item)
            print(item,flush=True)
    write_json(args.receipt,dict(inputs=len(xs),external_fixed=scope,slack_cases=res))


if __name__=="__main__":
    main()
