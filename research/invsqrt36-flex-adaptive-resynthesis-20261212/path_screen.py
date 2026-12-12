"""Explore cost 1.75 with one cached product across two paid HMRs."""

import argparse
from collections import Counter
import json
from pathlib import Path

from placement import FLEX, PREFERRED, TAGS, Y0, basis, lin, rem, solve, values
from core import span, trim
from place import closure
from screen import mat
from shared_chain import quad_candidates, quartic


def extension(space,trace,degree):
    poly=mat(tuple(space),degree)
    free=basis(space)[0]
    rel=basis([rem(poly,v) for v in trace])[1]
    return trim([rem(free,lin(trace,co)) for co in rel])


def compatible(seed, charts, V, counts):
    tags=[V[i]for i in TAGS]
    mat0=basis(Y0+tags)[0]
    wanted=[solve(mat0,z)>>len(Y0) for z in seed]
    for chart in charts:
        mask=chart["mask"]
        if any((c&mask).bit_count()%2 for c in wanted):
            continue
        p=(mask&-mask).bit_length()-1
        leaf=tags[p]
        target=Y0+[x^(leaf if mask>>i&1 else 0) for i,x in enumerate(tags) if i!=p]
        counts["width_candidates"]+=1
        if len(closure(seed,target))==len(target):
            return mask
    return None


def solve_trace(V,charts,counts,case_limit=0):
    trace=trim(V)
    late=closure(Y0,trace)
    for b in span(extension(late,trace,3))[1:]:
        counts["late_cubic_directions"]+=1
        early=closure(late+[b],trace)
        d4=mat(tuple(early),4)
        for a in span(extension(early,trace,5))[1:]:
            if not rem(d4,a):
                continue
            counts["first_degree_five_axes"]+=1
            seed=early+[a]
            if len(closure(seed,trace))<21:
                continue
            counts["near_full_after_free"]+=1
            placement=compatible(seed,charts,V,counts)
            if placement is None:
                continue
            counts["compatible_path"]+=1
            if case_limit and counts["compatible_path"]>case_limit:
                counts["truncated"]+=1
                return None
            local=Counter()
            for later,now,P in quad_candidates(early,late,a,b,local,2000):
                factor=quartic(early+[P],a,local,20000)
                if factor is not None:
                    counts.update(local)
                    return dict(a=a,b=b,early=early,late=late,P=P,first_pulse=now,last=later,
                                first_phase=factor,mask=placement)
            counts.update(local)
    return None


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("charts",type=Path)
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--limit",type=int,default=30)
    cli.add_argument("--candidates",default="all")
    args=cli.parse_args()
    all_paths=json.loads((FLEX/"paths.json").read_text())
    charts=json.loads(args.charts.read_text())
    result={}
    for obj in charts["items"]:
        no=obj["index"]
        if args.candidates!="all" and str(no) not in args.candidates.split(","):
            continue
        counts=Counter()
        found=solve_trace(values(all_paths[no]),obj["charts"],counts,args.limit)
        result[no]={"counts":counts,"factorization":found}
        print(no,counts,"pass" if found else "-",flush=True)
        if found:
            break
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
