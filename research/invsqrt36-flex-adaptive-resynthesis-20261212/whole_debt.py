"""Combine pending sign demands across a fixed sequence of paid measurements."""

import argparse
from ast import literal_eval
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from functools import cache
import io
import json
from pathlib import Path
import sys

from placement import FLEX, PREFERRED, TAGS, Y0, basis, lin, rem, solve, values
from screen import mat


def load_sibling():
    sys.path.insert(0,str(FLEX/"reverse"))
    argv=sys.argv
    try:
        sys.argv=[argv[0],str(FLEX/"base/witness.json")]
        import sibling
        return sibling
    finally:
        sys.argv=argv


def path(sibling,V,indices,budget):
    sibling.B=V
    output=io.StringIO()
    with redirect_stdout(output):
        result=sibling.solve(list(indices),budget)
    steps=literal_eval(output.getvalue().strip().split(" path ")[1])
    R=sibling.R
    S=R.close(())
    forward=[]
    for paid,w,labels in steps:
        assert len(labels)==1
        fs=[int(j) for j in labels[0].split("+")]
        choice=sum(1<<indices.index(j) for j in fs)
        assert choice in R.choices(S,paid+2)
        columns=Y0+[R.L[i]for i in S]
        target=R.L[choice]
        forward.append((columns,target,paid,labels[0]))
        S=R.close(R.canon(S+(choice,)))
    assert len(S)==len(indices)
    return result,forward[::-1]


def dynamic(steps):
    count=Counter()

    @cache
    def price(i,target):
        S=steps[i][0]
        for degree in range(2,11):
            if not rem(mat(tuple(S),degree),target):
                return degree-2
        raise ValueError("Missing sign even at degree ten")

    @cache
    def payoff(i,debt):
        count["states"]+=1
        c=price(i,debt)
        if i+1==len(steps):
            return Fraction(c)
        v=steps[i+1][1]
        clear=c+(payoff(i+1,0)+payoff(i+1,v))/2
        postpone=(payoff(i+1,debt)+payoff(i+1,debt^v))/2
        return min(clear,postpone)

    total=(payoff(0,0)+payoff(0,steps[0][1]))/2
    immediate=sum(Fraction(price(i,debt),2) for i,(_,debt,_,_) in enumerate(steps))
    return total,immediate,count


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--candidates",default="preferred")
    args=cli.parse_args()
    plans=json.loads((FLEX/"paths.json").read_text())
    selected=PREFERRED if args.candidates=="preferred" else map(int,args.candidates.split(","))
    sibling=load_sibling()
    report={}
    for index in selected:
        V=values(plans[index])
        low,steps=path(sibling,V,TAGS,1.75)
        total,direct,count=dynamic(steps)
        report[index]=dict(virtual_bound=low,minimum_for_deferred_full_settlement=float(total),
                           immediate_degree_cost=float(direct),
                           forward_path=[{"direction":label,"lower_paid_on_active_branch":j,
                                          "live_rank_including_constant":len(U)} for U,_,j,label in steps],
                           counts=count)
        print(index,float(total),float(direct),[p[3] for p in steps],flush=True)
    args.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
