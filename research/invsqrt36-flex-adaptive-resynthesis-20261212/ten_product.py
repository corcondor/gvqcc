"""Check ten-product finishes after reusing a published data prefix."""

import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

from placement import FLEX,Y0,basis,lin,rem,solve,values
from core import B,Y,combine,span,trim
from lift import prod2
from phase import kernel
from screen import mat
from unique import canon


def fit(U,f,max_kernel,counts):
    if rem(mat(tuple(U),2),f):
        counts["quadratic_inconsistent"]+=1
        return "no",None
    dim=len(kernel(U,f,2))
    if dim>max_kernel:
        counts["factor_search_limited"]+=1
        return "unknown",None
    recipe=next(prod2(U,f),None)
    counts["factored" if recipe is not None else "no_product"]+=1
    return ("yes" if recipe is not None else "no"),recipe


def finish(U,output,max_kernel,remaining):
    frame=basis(U)[0]
    axis=trim([rem(frame,y) for y in output])
    if len(axis)!=remaining:
        return {"remaining_output_rank":len(axis),"decision":"excluded" if len(axis)>remaining else "slack",
                "stats":{},"path":None}
    Z=span(axis)
    stats=Counter()
    unresolved=False

    @cache
    def search(s):
        nonlocal unresolved
        if len(s)==len(axis):
            return []
        stats["subspaces"]+=1
        active=U+[lin(axis,a) for a in s]
        coded=basis(s)[0]
        options={rem(coded,k) for k in range(1,len(Z))}-{0}
        for j in sorted(options):
            verdict,recipe=fit(active,Z[j],max_kernel,stats)
            if verdict=="unknown":
                unresolved=True
            if verdict!="yes":
                continue
            next_state=canon(s+(j,))
            downstream=search(next_state)
            if downstream is not None:
                # 'recipe' is relative to this state, whose quotient basis
                # can be rebuilt from the recorded coefficient masks.
                return [{"current_quotient":s,"added_quotient":j,"coefficients":recipe},
                        *downstream]
        return None

    result=search(())
    return {"remaining_output_rank":len(axis),"stats":stats,"path":result,
            "decision":"fit" if result is not None else "unresolved" if unresolved else "excluded"}


def mixed_values(ops):
    frame=B[:11].copy()
    for left,right,offset in ops:
        frame.append((combine(frame,left)&combine(frame,right))^combine(frame,offset))
    frame[2]=Y[2]
    frame[5]=Y[1]
    full=basis(frame)[0]
    assert len(full)==22 and all(solve(full,y) is not None for y in Y0)
    return frame


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--limit",type=int,default=0)
    cli.add_argument("--max-kernel",type=int,default=11)
    cli.add_argument("--prefix",type=int,choices=(5,6,7),default=7)
    cli.add_argument("--family",choices=("main","xor-second"),default="main")
    args=cli.parse_args()
    filename,trace=("paths.json",values) if args.family=="main" else ("xor_second.json",mixed_values)
    paths=json.loads((FLEX/filename).read_text())
    seen={}
    summary=Counter()
    details={}
    for index,ops in enumerate(paths):
        V=trace(ops)
        U=V[:11+args.prefix].copy()
        # Two output coordinates are relabelled by reversible XOR in
        # values(). The original prefix generates the same affine span.
        assert len(basis(U)[0])==len(U)
        frame=canon(U)
        if frame in seen:
            summary["duplicate_prefixes"]+=1
            continue
        seen[frame]=index
        evidence=finish(U,Y0,args.max_kernel,10-args.prefix)
        summary[evidence["decision"]]+=1
        details[index]=evidence
        if evidence["decision"]!="excluded" or len(seen)%40==0:
            print(index,evidence if evidence["decision"]!="excluded" else summary,flush=True)
        if args.limit and len(seen)>=args.limit:
            break
    report=dict(pinned_prefix_products=args.prefix,prefixes=len(seen),counts=summary,details=details)
    if args.family!="main":
        report["family"]=args.family
    args.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(summary,flush=True)


if __name__=="__main__":
    main()
