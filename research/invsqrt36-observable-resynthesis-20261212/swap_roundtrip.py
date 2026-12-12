"""Check corresponding forward/backward swaps jointly across the phase block."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from affine_screen import PARENT, PARENT_SHA
from circuit import parse, replay, sample, tape
from exit_span import affine_map

START, END = 7431, 8316
BACK = (8298, 8301, 8304, 8307, 8310, 8313)


def signatures(state, rows, gates, omitted, full):
    state = state.copy()
    series = []
    for i in range(START, END):
        if i in omitted:
            continue
        gate = gates[i]
        if gate.op == "Z_POW":
            angle = Fraction(rows[i].split()[2])
            if (4*angle).denominator != 1:
                series.append(state.q[gate.wires[0]] if state.active(gate) else 0)
        state.step(gate,full,{},track_phase=False)
    return state.q, series


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt",type=Path,required=True)
    args=parser.parse_args()
    _,rows=tape(PARENT,PARENT_SHA)
    gates=[parse(r) for r in rows]
    assert [rows[i] for i in range(START,START+6)] == [rows[i] for i in BACK]
    xs=sample(4096,seed=7431)
    full=(1<<len(xs))-1
    entrance=replay(gates,xs,{START})[START]
    ref_output,ref_rot=signatures(entrance,rows,gates,set(),full)
    assert len(ref_rot)==33
    result=[]
    for mask in range(1,64):
        omitted={i for j, back in enumerate(BACK) if mask >> j & 1 for i in (START+j, back)}
        output,rot=signatures(entrance,rows,gates,omitted,full)
        changed=[j for j,(a,b) in enumerate(zip(ref_rot,rot,strict=True)) if a!=b]
        first=next((ref_rot[j]^rot[j] for j in changed),0)
        witness=int(xs[(first & -first).bit_length()-1]) if first else None
        result.append({"omitted":sorted(omitted),"restored_data":output==ref_output,
                       "affine_exit_map":affine_map(output,ref_output,full) is not None,
                       "changed_rotation_predicates":changed,"first_rotation_witness":witness})
    receipt={"parent_sha256":PARENT_SHA,"window":[START,END],"sample_inputs":len(xs),
             "measurement_history":"all zero","cases":result}
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8", newline="\n")
    print(Counter((not r["changed_rotation_predicates"],r["restored_data"],r["affine_exit_map"])
                  for r in result),flush=True)


if __name__=="__main__":
    main()
