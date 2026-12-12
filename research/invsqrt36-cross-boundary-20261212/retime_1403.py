"""Physically move the b1403 reset on a classical history that retires q23 early."""

import argparse
from pathlib import Path
from itertools import combinations
import re

from common import PARENT, pinned, prove_window, serialize, write_json
from inv_guard import audit, NativeKMB


CONTROL=13336
EARLY=13445
LATE=13549
END=13567


def retime(rows):
    assert rows[CONTROL-1]=="HMR q14 b1388" and rows[LATE]=="HMR q23 b1403"
    assert rows[END-1]=="POP_CONDITION"
    assert not re.search(r"\bb1403\b"," ".join(rows[:LATE]))
    highest=max(map(int,re.findall(r"\bb(\d+)\b"," ".join(rows))))
    mode=f"b{highest+1}"
    early_coin=f"b{highest+2}"
    initial=[
        "BIT_INVERT b1384","BIT_INVERT b1388","PUSH_CONDITION if b1384",
        f"BIT_INVERT {mode} if b1388","POP_CONDITION","BIT_INVERT b1388","BIT_INVERT b1384",
            ]
    expose=[f"PUSH_CONDITION if {mode}",f"HMR q23 {early_coin}","POP_CONDITION"]
    restore=[
        f"BIT_INVERT {mode}",f"PUSH_CONDITION if {mode}","HMR q23 b1403","POP_CONDITION",
        f"BIT_INVERT {mode}",f"BIT_INVERT b1403 if {early_coin}",
    ]
    actual=initial+rows[CONTROL:EARLY]+expose+rows[EARLY:LATE]+restore+rows[LATE+1:END]
    physical=EARLY+len(initial)
    return actual,physical+1,physical+len(expose)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",required=True,type=Path)
    cli.add_argument("--ops",required=True,type=Path)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    header,rows=pinned()
    ops,target,first=retime(rows)
    evidence=prove_window(rows,CONTROL,END,ops,disjoint_repeats=True)
    result=serialize(header,rows[:CONTROL]+ops+rows[END:],rows,args.out)
    bdd,guard,*_=audit(NativeKMB.read(args.out))
    repeated={}
    checks=[(PARENT,rows,END),(args.out,rows[:CONTROL]+ops+rows[END:],CONTROL+len(ops))]
    for file,body,last in checks:
        conditions,ids,*_=audit(NativeKMB.read(file))
        by_bit={}
        for i in range(CONTROL,last):
            if body[i].startswith("HMR "):
                key=body[i].split()[2]
                by_bit.setdefault(key,[]).append(ids[i])
        repeated[file.name]=sum(len(r)-1 for r in by_bit.values())
        for others in by_bit.values():
            assert all(conditions.AND(a,b)==0 for a,b in combinations(others,2))
    evidence["disjoint_repeated_measurement_labels"]=repeated
    early=guard[target]
    reads=0
    for pc,row in enumerate(rows[EARLY:LATE],first):
        if re.search(r"\bq23\b",row):
            assert bdd.AND(early,guard[pc])==0
            reads+=1
    assert reads>0 and result["mean_paid"]==1425.3125
    evidence["probability_of_early_release"]=bdd.prob(early)
    evidence["former_measurement_index"]=LATE
    evidence["early_placement_index_before_edits"]=EARLY
    evidence["unreachable_q23_uses_for_early_release"]=reads
    evidence["statistics"]=result
    write_json(args.receipt,evidence)
    args.ops.write_text("\n".join(ops)+"\n",encoding="utf-8",newline="\n")
    print(evidence,flush=True)


if __name__=="__main__":
    main()
