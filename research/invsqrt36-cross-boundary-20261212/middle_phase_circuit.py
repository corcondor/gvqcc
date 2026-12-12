"""Replace the m2-only carry recomputation by its direct phase."""

import argparse
from pathlib import Path

from common import PARENT, pinned, prove_window, serialize, write_json
from borrow_schedule import ranges, audit, NativeKMB


START=9235
STOP=11187


def move_sign(rows,beg,repeat,end,first):
    """For m4=0 and m2=1, repay c2 from p(1+y) without storing p."""
    q35,low,target=rows[repeat].split()[1:]
    assert q35=="q35" and target=="q14"
    seed=int(rows[first].split()[-1][1:])
    m2,m4=f"b{seed+1}",f"b{seed+3}"
    aff=rows[repeat+1].split()
    assert aff[0]=="CX" and aff[2]=="q14"
    carry=aff[1]
    pos=repeat+2
    invert=rows[pos]=="X q14"
    pos+=int(invert)
    assert rows[pos]==f"Z q14 if {m2}"
    c1=rows[pos+1].split()
    product=rows[pos+2].split()
    assert c1[0]=="CZ" and product[0:2]==["CZ","q14"] and product[-2:]==["if",m2]
    high=product[2]
    assert c1[2]==high and low!=high
    assert rows[pos+3]==f"PUSH_CONDITION if {m4}"

    direct=[
        f"Z {carry}",f"CZ {carry} {high}",f"CZ {c1[1]} {high}",
        f"X {high}",f"CCZ {q35} {low} {high}",f"X {high}",
    ]
    if invert:
        direct.extend(["NEG",f"Z {high}"])

    # For m4=1, use the original arithmetic and all its corrections.
    assert rows[beg].startswith("PUSH_CONDITION if ") and rows[end]=="POP_CONDITION"
    old=[f"PUSH_CONDITION if {m4}",*rows[repeat:end],"POP_CONDITION"]
    new=[
        f"BIT_INVERT {m4}",f"PUSH_CONDITION if {m4}",f"PUSH_CONDITION if {m2}",
        *direct,"POP_CONDITION","POP_CONDITION",f"BIT_INVERT {m4}",
    ]
    return old+new


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",required=True,type=Path)
    cli.add_argument("--ops",required=True,type=Path)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    header,rows=pinned()
    bdd, guards,*_=audit(NativeKMB.read(PARENT))
    points=ranges(rows,guards,bdd)
    ops=rows[START:STOP]
    for first,repeat,end in reversed(points):
        begin=repeat-1
        ops[begin-START:end+1-START]=move_sign(rows,begin,repeat,end,first)
    evidence=prove_window(rows,START,STOP,ops)
    stats=serialize(header,rows[:START]+ops+rows[STOP:],rows,args.out)
    assert stats["mean_paid"]==1425.3125 and stats["mean_hmr"]==1159.9375
    assert stats["ccx"]==1343.1875 and stats["ccz"]==28.125
    write_json(args.receipt,{"window":[START,STOP],"rows":len(points),
                             "measured_carry_saved":3.5,"statistics":stats,"proof":evidence})
    args.ops.write_text("\n".join(ops)+"\n",encoding="utf-8",newline="\n")
    print(stats,flush=True)


if __name__=="__main__":
    main()
