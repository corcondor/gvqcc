"""Causal pending-phase feasibility with explicit budgets for every leaf."""

import argparse
from collections import Counter
from functools import cache
from itertools import product
import json
from pathlib import Path

from placement import FLEX,TAGS,Y0,basis,lin,rem,solve,values
from core import trim
from screen import mat
from whole_debt import load_sibling,path


def canonical(columns):
    space=basis(columns)[0]
    out=[]
    for p in sorted(space):
        v=space[p][0]
        for row in reversed(out):
            k=row.bit_length()-1
            if v>>k&1:
                v^=row
        out.append(v)
    return tuple(out)


@cache
def matrix(columns):
    return basis(columns)[0]


def parity_space(columns,offset):
    C=canonical(columns)
    return C,rem(matrix(C),offset)


def intersect(left,right,shift):
    L,l=left
    R,r=right
    delta=l^r^shift
    if L==R:
        return (L,l) if not rem(matrix(L),delta) else None
    AB=basis([*L,*R])[0]
    rule=solve(AB,delta)
    if rule is None:
        return None
    aligned=l^lin(L,rule&((1<<len(L))-1))
    deps=basis([rem(matrix(R),a) for a in L])[1]
    return parity_space([lin(L,rule) for rule in deps],aligned)


def budgets(V,steps,limit,max_states):
    """Allow independent polynomial payments at every node up to its leaf cap."""
    n=len(steps)
    total=int(limit*(1<<n))
    counts=Counter()

    @cache
    def phase_space(i,k):
        available=steps[i][0] if i>=0 else trim(V)
        # The virtual full array includes 1 in the leading coordinate.
        assert available[0]==Y0[0]
        return canonical([w for w,_ in mat(tuple(available),k+2).values()])

    leaves={}
    for c in range(total+1):
        s=phase_space(n-1,c)
        leaves[(s,0,c)]=(c,(c,))
    possible=leaves
    for i in range(n-2,-2,-1):
        target=steps[i+1][1]
        required=steps[i+1][2]
        following={}
        for (A,a,h0),(B,b,h1) in product(possible,repeat=2):
            total_cost=possible[A,a,h0][0]+possible[B,b,h1][0]
            if total_cost>total or max(h0,h1)<required:
                continue
            counts["pairs"]+=1
            if counts["pairs"]>max_states:
                return {"status":"limited","counts":counts,"tested_budget":limit}
            common=intersect((A,a),(B,b),target)
            if common is None:
                continue
            h=min(h0,h1)
            C,c=common
            D,d=parity_space([*C,*phase_space(i,h)],c)
            if i==-1 and d:
                continue
            k=(D,d,h)
            if k in following and following[k][0]<=total_cost:
                continue
            prefix=possible[A,a,h0][1]+possible[B,b,h1][1]
            following[k]=(total_cost,prefix)
        counts[f"subspaces_at_{i+1}"]=len(following)
        possible=following
        if not possible:
            return {"status":"excluded","counts":counts,"tested_budget":limit}
    best=min(possible.values())
    return {"status":"linear_feasible","minimum_relaxed":best[0]/(1<<n),
            "upper_spends_by_leaf":best[1],"counts":counts,"tested_budget":limit}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cases",default="25,27,31,33,126,794,846,847,840")
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--budget",type=float,default=1.75)
    cli.add_argument("--state-limit",type=int,default=12000)
    args=cli.parse_args()
    plans=json.loads((FLEX/"paths.json").read_text())
    sibling=load_sibling()
    report={}
    for key in map(int,args.cases.split(",")):
        V=values(plans[key])
        lower,steps=path(sibling,V,TAGS,args.budget)
        result=budgets(V,steps,args.budget,args.state_limit)
        report[key]=result|{"sibling_bound":lower,"measurement_order":[s[-1]for s in steps]}
        print(key,report[key],flush=True)
        matrix.cache_clear()
    args.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
