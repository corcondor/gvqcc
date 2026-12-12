"""Seek an early-paid AND that also repays a later HMR debt."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from placement import FLEX, Y0, basis, inds, lin, rem, solve, values
from core import span, trim, quad
from place import closure
from phase import cubic, kernel
from screen import mat


def available(V):
    trace=trim(V)
    return closure(Y0,trace),trace


def quad_candidates(early,late,first,second,counts,plane_limit):
    # A is computed before the first paid phase and holds through the
    # second HMR; its own erasure is free since both factors are in late.
    from_early=basis(early)[0]
    T5=mat(tuple(early),5)
    T4=mat(tuple(early),4)
    T3=mat(tuple(early),3)
    L2=mat(tuple(late),2)
    target=rem(T4,first)
    wanted=rem(L2,second)
    if not target or not wanted or rem(mat(tuple(late),3),second):
        return
    base=kernel(late,second,3)
    witness=span(base)
    counts["cubic_kernel_dimension"]+=len(base)
    eligible=[(mask,lin(late,mask)) for mask in sorted(witness[1:])]
    eligible=[(mask,val) for mask,val in eligible if not rem(T5,val&first)]
    used=set()
    late_span=basis(late)[0]
    for (x,a),(y,b) in combinations(eligible,2):
        if x^y<y:
            continue
        counts["planes_examined"]+=1
        if plane_limit and counts["planes_examined"]>plane_limit:
            return
        P=a&b
        residue=rem(late_span,P)
        if residue in used:
            continue
        used.add(residue)
        fit=solve(basis([rem(L2,P&u) for u in late])[0],wanted)
        if fit is None:
            continue
        counts["later_single_CCZ_realizations"]+=1
        rows=basis([rem(T4,P&u) for u,_ in T3.values()])[0]
        if solve(rows,target) is None:
            continue
        counts["earlier_quartic_feasible"]+=1
        first_a,first_b=solve(from_early,a),solve(from_early,b)
        assert first_a is not None and first_b is not None
        yield (x,y,fit),(first_a,first_b),P


def quartic(V,f,counts,max_planes=0):
    M=mat(tuple(V),3)
    if not rem(M,f):
        z=cubic(V,f)
        return [z] if z is not None else None
    K=kernel(V,f,4)
    kvalues=[lin(V,a) for a in K]
    counts["quartic_kernel_dimension"]=len(K)
    D2=trim(quad(kvalues))
    D3=trim([x&y for x in kvalues for y in D2])
    r=rem(M,f)
    masks=[]
    words={}
    for a in sorted(span(K)[1:]):
        x=lin(V,a)
        if solve(basis([rem(M,x&y) for y in D3])[0],r) is None:
            continue
        masks.append(a)
        words[a]=x
    counts["quartic_admissible_factors"]+=len(masks)
    for a,b in combinations(masks,2):
        if (a^b)<b:
            continue
        counts["quartic_planes"]+=1
        if max_planes and counts["quartic_planes"]>max_planes:
            counts["quartic_truncated"]+=1
            return None
        P=words[a]&words[b]
        if solve(basis([rem(M,P&g) for g in D2])[0],r) is None:
            continue
        counts["quartic_linear_pass"]+=1
        fct=cubic(V+[P],f)
        if fct is not None:
            return [(a,b),fct]
    return None


def case(ops,steps,limit,max_planes):
    V=values(ops)
    late,trace=available(V)
    second,first=steps[0][1],steps[1][1]
    early=closure(late+[second],trace)
    T5=mat(tuple(early),5)
    counts=Counter()
    assert not rem(T5,first) and rem(mat(tuple(early),4),first)
    assert len(closure(early+[first],trace))==len(trace)
    for tail,head,P in quad_candidates(early,late,first,second,counts,limit):
        fact=quartic(early+[P],first,counts,max_planes)
        if fact is not None:
            return {"counts":counts,"early":early,"late":late,
                    "first":first,"second":second,"shared_controls":head,
                    "first_correction":fact,"second_cubic":tail}
    return {"counts":counts,"early_rank":len(early),"late_rank":len(late)}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--plane-limit",type=int,default=18000)
    cli.add_argument("--quartic-limit",type=int,default=0)
    cli.add_argument("--cases",default="all")
    args=cli.parse_args()
    plans=json.loads((FLEX/"paths.json").read_text())
    matches=json.loads((FLEX/"matches.json").read_text())
    result={}
    for x,steps in matches.items():
        if [s[0]for s in steps]!=[1,3]:
            continue
        if args.cases!="all" and x not in args.cases.split(","):
            continue
        out=case(plans[int(x)],steps,args.plane_limit,args.quartic_limit)
        result[x]=out
        print(x,dict(out["counts"]),"factorized","first_correction"in out,flush=True)
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
