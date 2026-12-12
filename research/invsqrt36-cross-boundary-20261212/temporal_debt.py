"""Causal phase repayment on the pinned InvSqrt tape.

Data and sign observations follow one fixed measurement history at a time.
The implication tests can exclude a construction on a subset of inputs.
A fit is only a candidate until checked on the complete symbolic tape.
"""

import argparse
from itertools import combinations, product
from pathlib import Path

import numpy as np

from common import PARENT, pinned, write_json
from borrow_schedule import ranges, audit, NativeKMB
from csa_search import extend, solve
from spectator import State, panel, parse


def history(rows, xs, begin, end, coins):
    gates=list(map(parse, rows[:end]))
    state=State.initial(xs)
    full=(1<<len(xs))-1
    cuts={}
    event={}
    enabled={}
    changed=True
    for pc, gate in enumerate(gates):
        if pc>=begin:
            if len(state.stack)==1 and (changed or pc==begin):
                cuts[pc]=tuple(state.q)
            enabled[pc]=state.active(gate)
            if gate.op=="HMR" and enabled[pc]:
                event[pc]=state.q[gate.wires[0]]
        state.step(gate, full, coins, track_phase=False)
        if gate.op in ("CCX","CSWAP","HMR","POP_CONDITION"):
            changed=True
        elif len(state.stack)==1:
            changed=False
    return cuts,event,enabled


def causal_span(cuts,full,exclude=()):
    matrix={}
    names=[]
    seen=set()
    for at,vector in cuts:
        wires=[(j,v) for j,v in enumerate(vector) if j not in exclude and v]
        features=[((),full)]+[((w,),v) for w,v in wires]
        features.extend(((i,j),a&b) for (i,a),(j,b) in combinations(wires,2))
        for term,value in features:
            if not value or value in seen:
                continue
            seen.add(value)
            if extend(matrix,value,1<<len(names)) is None:
                names.append((at,term))
    return matrix,names


def clauses(names, mask):
    return [term for j,term in enumerate(names) if mask>>j&1]


def output_case(matrix,names,debt):
    found=solve(matrix,debt)
    return {"phase_rank":len(matrix),"target_in_span":found is not None,
            "terms":clauses(names,found) if found is not None else []}


def middle(rows, xs):
    lo,hi=9235,11187
    bdd, guards,*_=audit(NativeKMB.read(PARENT))
    onsets=ranges(rows,guards,bdd)
    cuts,events,_=history(rows,xs,lo,hi+3,{})
    full=(1<<len(xs))-1
    report=[]
    for index,(first,recompute,end) in enumerate(onsets):
        label=int(rows[first].split()[-1][1:])
        m2=rows.index(f"HMR q15 b{label+1}",first,recompute)
        m4=rows.index(f"HMR q30 b{label+3}",m2,recompute)
        windows=[]
        for boundary in (end+1,onsets[min(index+2,len(onsets)-1)][2]+1):
            free2,ref2=causal_span([(n,v) for n,v in cuts.items() if m2<n<=boundary],full)
            free4,ref4=causal_span([(n,v) for n,v in cuts.items() if m4<n<=boundary],full)
            windows.append({
                "end":boundary,"m2":output_case(free2,ref2,events[m2]),
                "m4":output_case(free4,ref4,events[m4]),
                "both":output_case(free4,ref4,events[m2]^events[m4]),
            })
        evidence={"row":index+1,"measure_at":[m2,m4],"recompute_at":recompute,"windows":windows}
        report.append(evidence)
        print("row",index+1, [[v[k]["phase_rank"] for k in ("m2","m4","both")] for v in windows],
              [[v[k]["target_in_span"] for k in ("m2","m4","both")] for v in windows],flush=True)
    return {"panel_inputs":len(xs),"conditional_format":"fixed zero auxiliary coins",
            "schedule":report}


def upstream(rows, xs):
    stop=13549
    coins=(1384,1385,1388)
    parsed=list(map(parse,rows[:stop]))
    known={b:max(i for i,g in enumerate(parsed) if g.op=="HMR" and g.bit==b) for b in coins}
    full=(1<<len(xs))-1
    output=[]
    for mask in product((0,1),repeat=len(coins)):
        overrides=dict(zip(coins,mask,strict=True))
        cuts,events,enabled=history(rows,xs,13025,stop+2,overrides)
        # Every guarded quantum use of q23 matters, including the phase gates.
        last=max(i for i in enabled if i<stop and enabled[i] and 23 in parsed[i].wires)
        start=max(last,*known.values())+1
        candidates=[(i,v) for i,v in cuts.items() if start<=i<=stop]
        if not candidates:
            # The final measurement is itself always a legal cut.
            raise AssertionError((mask,start))
        t=events[stop]
        assert t and all(v[23]==t for i,v in candidates)
        M,names=causal_span(candidates,full,exclude=(23,))
        row={"coins":overrides,"last_active_use":last,"start_after_guard_and_use":start,
             "first_placement":candidates[0][0],"cuts":[i for i,v in candidates],
             "debt":output_case(M,names,t)}
        output.append(row)
        print(mask,"last",last,"fit",row["debt"]["target_in_span"],"rank",len(M),flush=True)
    return {"panel_inputs":len(xs),"branch_axes":coins,"histories":output,"paid_if_unmodified":1.5}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("middle","upstream"))
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    _,rows=pinned()
    xs=panel()
    action={"middle":middle,"upstream":upstream}[args.mode]
    write_json(args.receipt,action(rows,xs))


if __name__=="__main__":
    main()
