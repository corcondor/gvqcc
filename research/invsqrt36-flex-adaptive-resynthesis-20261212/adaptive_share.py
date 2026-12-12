"""Synthesize two sibling CCZ phases with one earlier shared product."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from placement import FLEX,TAGS,Y0,basis,lin,rem,solve,values
from core import span
from phase import kernel,cubic
from screen import mat
from whole_debt import load_sibling,path
from place import closure
from path_screen import compatible,extension


def carrier_space(last,sign,counts):
    words=span(kernel(last,sign,3))[1:]
    q2=mat(tuple(last),2)
    linear=basis(last)[0]
    seen=set()
    for a,b in combinations(sorted(words),2):
        if a^b<b:
            continue
        p=lin(last,a)&lin(last,b)
        remainder=rem(linear,p)
        if remainder in seen:
            continue
        seen.add(remainder)
        restriction=basis([rem(q2,p&x) for x in last])[0]
        c=solve(restriction,rem(q2,sign))
        if c is not None:
            counts["last_phase_carriers"]+=1
            yield p,(a,b,c)


def cubic_or_free(V,target):
    if not rem(mat(tuple(V),2),target):
        return []
    return cubic(V,target)


def outer_cubics(V,Q,target,other,counts,cap):
    remainder=rem(Q,target)
    if not remainder:
        yield [],cubic_or_free(V,other)
        return
    a_codes=[1<<i for i in range(1,len(V))]
    a_codes.extend(a^b for a,b in combinations(a_codes.copy(),2))
    pairs=0
    for (i,a),(j,b) in combinations([(m,lin(V,m)) for m in a_codes],2):
        pairs+=1
        if pairs>cap:
            counts["factor_search_truncated"]+=1
            return
        mat0,nulls=basis([rem(Q,a&b&x) for x in V])
        c=solve(mat0,remainder)
        if c is None:
            continue
        counts["first_branch_linear_fits"]+=1
        for choice in [c,*(c^k for k in nulls[:6])]:
            second=other^(a&b&lin(V,choice))
            cc=cubic_or_free(V,second)
            if cc is not None:
                yield [i,j,choice],cc


def share(first,f,second,g,last,h,counts,cap):
    assert all(solve(basis(first)[0],v) is not None for v in second)
    assert all(solve(basis(second)[0],v) is not None for v in last)
    if rem(mat(tuple(last),3),h):
        counts["last_sign_above_degree_three"]+=1
        return None
    for P,controls in carrier_space(last,h,counts):
        if solve(basis(second)[0],P) is not None:
            counts["carrier_already_affine"]+=1
            continue
        phase0=mat(tuple(first+[P]),2)
        core=second+[P]
        phase1=mat(tuple(core),3)
        if rem(phase1,g):
            counts["middle_sign_above_degree_three"]+=1
            continue
        union=basis([x for x,_ in phase0.values()]+[x for x,_ in phase1.values()])[0]
        if rem(union,f):
            counts["first_sign_outside_joint_span"]+=1
            continue
        counts["joint_linear_feasible"]+=1
        only_second=cubic_or_free(core,g)
        if only_second is None:
            continue
        counts["active_second_phase_factorized"]+=1
        for c0,c1 in outer_cubics(core,phase0,f,g,counts,cap):
            if c1 is None:
                continue
            return {"P":P,"last_factors":controls,"B_only":only_second,
                    "A_only":c0,"A_and_B":c1,
                    "first_space":first,"second_space":second,"last_space":last,
                    "first_sign":f,"second_sign":g,"last_sign":h}
    return None


def try_case(sibling,ops,charts,cap,replace_suffix):
    vals=values(ops)
    lower,steps=path(sibling,vals,TAGS,1.75)
    result={"sibling_bound":lower,"order":[s[-1]for s in steps]}
    if len(steps)!=3:
        return result|{"skipped":"not a three-measurement prefix"}
    (first,f,_,_),(second,g,_,_),(last,h,_,_)=steps
    counts=Counter()
    placement=compatible(first+[f],charts,vals,counts)
    result["mask"]=placement
    result["counts"]=counts
    if not replace_suffix:
        result["factorization"]=share(first,f,second,g,last,h,counts,cap)
        return result
    last=closure(Y0,first)
    for h in span(extension(last,first,3))[1:]:
        counts["last_choices"]+=1
        second=closure(last+[h],first)
        for g in span(extension(second,first,4))[1:]:
            counts["middle_choices"]+=1
            if len(closure(second+[g],first))!=len(first):
                continue
            counts["reachable_suffixes"]+=1
            hit=share(first,f,second,g,last,h,counts,cap)
            if hit is not None:
                result["factorization"]=hit
                return result
    return result


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("charts",type=Path)
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--cases",default="25,27,31,33,126,794,846,847,840")
    cli.add_argument("--pair-cap",type=int,default=9000)
    cli.add_argument("--replace-suffix",action="store_true")
    args=cli.parse_args()
    plans=json.loads((FLEX/"paths.json").read_text())
    charts={v["index"]:v["charts"] for v in json.loads(args.charts.read_text())["items"]}
    solver=load_sibling()
    out={}
    for j in map(int,args.cases.split(",")):
        result=try_case(solver,plans[j],charts[j],args.pair_cap,args.replace_suffix)
        out[j]=result
        print(j,"candidate" if result.get("factorization") else result,flush=True)
        if result.get("factorization") and result["mask"] is not None:
            break
    args.receipt.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
