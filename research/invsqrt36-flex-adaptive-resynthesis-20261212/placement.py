"""Place a width-20 chart for each surviving adaptive trace before its last product."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
FLEX=HERE.parent/"invsqrt36-free-intermediates-20261212"
CURRENT=Path.cwd()
sys.path.insert(0,str(FLEX))
os.environ["TRIPLE_HOME"]=str(FLEX)
os.chdir(FLEX)
from core import basis,inds,lin,one,quad,rem,solve
from place import TAGS,Y0,lt,values
from screen import screen
from unique import canon
os.chdir(CURRENT)

PREFERRED=(25,26,27,28,29,30,31,32,33,34,35,36,126,794,846,847)
CONTROL=(1<<TAGS.index(6))|(1<<TAGS.index(8))


def placements(ops):
    V=values(ops)
    axes=[V[j]for j in TAGS]
    for mask in range(1,1<<len(axes)):
        if mask&CONTROL:
            continue
        pivot=inds(mask)[0]
        measured=axes[pivot]
        live=[v^(measured if mask>>i&1 else 0) for i,v in enumerate(axes) if i!=pivot]
        if solve(basis(quad(Y0[:-1]+live))[0],measured) is not None:
            yield mask,live


def build_prefix(ops,mask,label):
    vals=values(ops)
    q=[36]+lt.NOMINAL[1:21]
    code=["CX q31 q18","X q18"]
    for j,(a,b,c) in enumerate(ops[:10],11):
        def translate(indices):
            return [q[h] for h in indices]
        code+=lt.product(translate(a),translate(b),q[j])+lt.pulse(translate(c),q[j])
    code+=["CX q12 q20","X q20","CX q12 q31","X q31"]
    measurement,*rest=[TAGS[j] for j in inds(mask)]
    for h in rest:
        code+=lt.pulse([q[measurement]],q[h])
        vals[h]^=vals[measurement]
    reg={q[i]:vals[i] for i in range(1,21) if i!=measurement}
    code+=[f"HMR q{q[measurement]} b{label}"]+lt.guard(label,lt.correct(reg,vals[measurement]))
    code+=lt.product([q[6]],[q[20]],q[measurement])+lt.pulse([q[6],q[8]],q[measurement])
    vals[measurement]=vals[21]
    return code,q,vals[:21]


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--candidates",default="all")
    args=cli.parse_args()
    root=json.loads((FLEX/"paths.json").read_text())
    raw=json.loads((FLEX/"frontier.json").read_text())
    selected=[i for i,_,_,cost in raw if isinstance(cost,float) and cost<=1.75]
    if args.candidates!="all":
        selected=list(map(int,args.candidates.split(",")))
    ordered=sorted(selected,key=lambda i:(i not in PREFERRED,i))
    items=[]
    total=Counter()
    for j in ordered:
        cuts=[]
        n=Counter()
        for mask,chart in placements(root[j]):
            n["placed"]+=1
            detail={}
            lower=screen(chart,indices=[],detail=detail)
            if lower is None:
                n["needs_adaptive_test"]+=1
                cuts.append({"mask":mask,"axes":[TAGS[k]for k in inds(mask)],"dims":detail["dims"]})
            else:
                n[f"bound_{lower}"]+=1
        items.append(dict(index=j,counts=n,charts=cuts))
        print(j,dict(n),flush=True)
        total.update(n)
    args.receipt.write_text(json.dumps(dict(total=total,items=items),separators=(",",":"))+"\n",
                            encoding="utf-8",newline="\n")
    print(total,flush=True)


if __name__=="__main__":
    main()
