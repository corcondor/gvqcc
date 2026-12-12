"""Try physical realizations of the new three-direction lower-bound paths."""

import argparse
from collections import Counter
from itertools import combinations,count
import json
from pathlib import Path
import re
import sys

from placement import FLEX,TAGS,Y0,basis,build_prefix,lin,lt,rem,solve,values
from core import E,inds
from phase import cubic
from place import change,closure,erase
from screen import mat
from shared_chain import quartic
from whole_debt import load_sibling,path
from path_screen import compatible


def synthesize(V,sign,degree,counters,extra=False):
    if degree==1:
        z=cubic(V,sign)
        return [z] if z is not None else None
    if degree==2:
        found=quartic(V,sign,counters,2000)
        if found is not None or not extra:
            return found
        coarse=[(8,16),(32,64),(64,128)]
        coarse.extend((1<<a,1<<b) for a,b in combinations(range(1,min(len(V),8)),2))
        live=basis(V)[0]
        for a,b in dict.fromkeys(coarse):
            p=lin(V,a)&lin(V,b)
            if not rem(live,p):
                continue
            counters["extra_first_tested"]+=1
            trial=Counter()
            found=quartic(V+[p],sign,trial,800)
            counters.update(trial)
            if found is not None:
                return [(a,b),*found]
    return None


def get_projection(V,q,target,bank):
    W=closure(target,V)
    assert len(W)==len(V)
    ops=change(V,W,q)
    b=next(bank)
    for _ in range(len(V)-len(target)-1):
        next(bank)
    ops+=erase(W,q,len(target),b)
    return ops,q[:len(target)]


def emit_sign(U,q,sign,terms,bit,bank):
    reg={w:v for w,v in zip(q[1:],U[1:],strict=True)}
    cols=U.copy()
    wires=q.copy()
    ops=[]
    temporary=[]
    for factors in terms:
        used=[[wires[i] for i in inds(a)] for a in factors]
        target=cols[0]
        for f in factors:
            target &= lin(cols,f)
        if len(factors)==2:
            free=next(w for w in sorted(lt.PHYS) if w not in reg)
            ops+=lt.product(*used,free)
            temporary.append((free,target))
            reg[free]=target
            cols.append(target)
            wires.append(free)
        else:
            ops+=lt.controlled(used,"CCZ")
            ops+=lt.correct(reg,sign^target)
    for q0,f in reversed(temporary):
        reg.pop(q0)
        c=next(bank)
        ops+=[f"HMR q{q0} b{c}"]+lt.guard(c,lt.correct(reg,f))
    return lt.guard(bit,ops)


def build(ops,steps,mask,bank,formulas,complete=True):
    tape,q,V=build_prefix(ops,mask,next(bank))
    for (U,phase,_,_),terms in zip(steps,formulas,strict=True):
        upcoming=U+[phase]
        moves,q=get_projection(V,q,upcoming,bank)
        tape+=moves
        bit=next(bank)
        tape+=[f"HMR q{q[-1]} b{bit}"]
        q=q[:-1]
        V=U
        if complete:
            tape+=emit_sign(U,q,phase,terms,bit,bank)
    end,q=get_projection(V,q,Y0,bank)
    return tape+end,q


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("charts",type=Path)
    cli.add_argument("--cases",default="25,27,33,126,794,846,847,840")
    cli.add_argument("--receipt",type=Path,required=True)
    cli.add_argument("--out-ops",type=Path,required=True)
    cli.add_argument("--extra-first",action="store_true")
    args=cli.parse_args()
    paths=json.loads((FLEX/"paths.json").read_text())
    charts={v["index"]:v["charts"] for v in json.loads(args.charts.read_text())["items"]}
    sibling=load_sibling()
    result={}
    for j in map(int,args.cases.split(",")):
        values0=values(paths[j])
        low,steps=path(sibling,values0,TAGS,1.75)
        counts=Counter()
        mask=compatible(steps[0][0]+[steps[0][1]],charts[j],values0,counts)
        formulas=[synthesize(V,f,k,counts,args.extra_first and i==0)
                  for i,(V,f,k,_) in enumerate(steps)]
        entry={"mask":mask,"orders":[s[-1]for s in steps],
               "factors":[recipe is not None for recipe in formulas],"stats":counts}
        result[j]=entry
        print(j,entry,flush=True)
        if mask is None or any(x is None for x in formulas):
            continue
        sys.path.insert(0,str(FLEX/"fixdata"))
        import check_layout as proof
        t,s,u,v=proof.load()
        max_bit=max(int(b) for row in t for b in re.findall(r"\bb(\d+)\b",row))
        bank=count(max_bit+1)
        code,wires=build(paths[j],steps,mask,bank,formulas)
        mapping=dict(zip(E[1:],wires[1:],strict=True))
        state=proof.check_layout(t,s,u,v,code,mapping,complete=True)
        code+=lt.finish(mapping)
        total=11+sum(len(x) for x in formulas)/2
        path0=args.out_ops
        path0.write_text("\n".join(code)+"\n",encoding="utf-8",newline="\n")
        entry.update(gates=len(code),local_paid=total,full_domain=proof.sym.N,
                     symbolic_measurements=len(state.hmr))
        print(j,entry,flush=True)
        break
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
