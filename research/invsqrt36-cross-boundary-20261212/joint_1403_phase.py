"""Analyze the phase of the unsafe early b1403 move jointly with its old CCZ."""

import argparse
from collections import Counter
from pathlib import Path

from common import pinned, write_json
from csa_search import lin, solve
from spectator import State, fit_product, panel, parse
from temporal_debt import causal_span
from retime_1403 import EARLY, LATE


BLOCKING=13440
AFTER=13710
COINS={1384:0,1385:0,1388:0,2137:1,1403:0}


def replay(rows, xs):
    full=(1<<len(xs))-1
    state=State.initial(xs)
    changed=False
    observations={}
    f=g=None
    for index,row in enumerate(rows[:AFTER]):
        gate=parse(row)
        if index==BLOCKING:
            assert state.active(gate) and gate.wires[0]==23 and gate.op=="CCZ"
            a,b,c=gate.wires
            g=state.q[a]&state.q[b]&state.q[c]
        if index==LATE:
            f=state.q[23]
        if EARLY<=index and len(state.stack)==1 and (changed or index in (EARLY,LATE,LATE+1)):
            columns=state.q.copy()
            if index<=LATE:
                columns[23]=0
            observations[index]=columns
        state.step(gate,full,COINS,track_phase=False)
        if gate.op in ("CCX","CSWAP","HMR","POP_CONDITION"):
            changed=True
        elif len(state.stack)==1:
            changed=False
    assert f and g and (g&f)==g
    return full,f,g,observations


def signature(columns,full,target):
    forms=fit_product([full,*columns],full,target)
    if forms is None:
        return None
    # Establish the least number of linear equations needed for a single
    # conjunction whenever all 2^r truth words occur on this panel.
    values=[lin([full,*columns],m) for m in forms]
    # To count image words, use the projected truth columns, not all raw inputs.
    cells=[full]
    for column in values:
        cells=[item&sector for item in cells for sector in (full^column,column)]
        cells=[v for v in cells if v]
        if len(cells)>4096:
            break
    rank=len(values)
    return {"affine_factors":rank,"all_factor_words":len(cells)==1<<rank,
            "factor_count_certificate":rank if len(cells)==1<<rank else None}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    _,rows=pinned()
    xs=panel()
    full,f,g,observations=replay(rows,xs)
    matrix,_=causal_span(observations.items(),full)
    evidence={}
    for name,v in (("original_debt",f),("blocking_ccz",g),("xor_debt",f^g)):
        costs=Counter()
        for _,live in observations.items():
            detail=signature(live,full,v)
            key=str(detail["affine_factors"]) if detail else "no_single_conjunction"
            costs[key]+=1
        evidence[name]={"ones_on_panel":v.bit_count(),"quadratic_phase_fit":solve(matrix,v) is not None,
                        "conjunction_factor_counts":costs}
    result={"inputs":len(xs),"active_history":COINS,"cuts":[*observations],
            "quadratic_span_dimension":len(matrix),"rows":evidence}
    write_json(args.receipt,result)
    print(evidence,flush=True)


if __name__=="__main__":
    main()
