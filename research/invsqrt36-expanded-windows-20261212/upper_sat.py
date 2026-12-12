"""Solve unrestricted affine control factors for the last interior CSA pairs."""

import argparse
from functools import reduce
from itertools import combinations
import json
from pathlib import Path

import csa_search as gf
import upper_strip as upper
from build_csa import FLEX, FLEX_SHA, tape
from spectator import State, panel, parse

import z3


def factor(choices,project,target,timeout_ms):
    """Synthesize each individual product at its specified time."""
    controls=[]
    monomials=[]
    for t,local in enumerate(choices):
        indices,columns=[],[]
        affine={}
        for j,v in enumerate(local):
            if gf.extend(affine,v,1<<j) is None:
                indices.append(j)
                columns.append(v)
        assert indices[0]==0
        A=z3.BoolVector(f"a{t}_",len(columns))
        B=z3.BoolVector(f"b{t}_",len(columns))
        controls.append((A,B,indices))
        for j,k in combinations(range(1,len(columns)),2):
            value=project(columns[j]&columns[k])
            if value:
                atom=z3.Xor(z3.And(A[j],B[k]),z3.And(A[k],B[j]))
                monomials.append((value,atom))

    space,_=gf.basis([v for v,_ in monomials])
    coefficients=gf.solve(space,target)
    if coefficients is None:
        return {"status":"excluded_linear","dimension":len(space)}
    if not coefficients:
        return {"status":"free","dimension":len(space),"masks":[[0,0] for _ in choices]}
    solver=z3.Solver()
    solver.set(timeout=timeout_ms)
    for A,B,_ in controls:
        solver.add(z3.Not(A[0]),z3.Not(B[0]))
    relations={}
    for value,atom in monomials:
        coord=gf.solve(space,value)
        while coord:
            bit=coord&-coord
            coord^=bit
            relations.setdefault(bit,[]).append(atom)
    for bit,terms in relations.items():
        solver.add(reduce(z3.Xor,terms)==z3.BoolVal(bool(coefficients&bit)))
    status=solver.check()
    data={"status":str(status),"dimension":len(space),"affine_columns":[len(g[2]) for g in controls]}
    if status==z3.sat:
        model=solver.model()
        masks=[]
        residual=target
        for cols,(A,B,indices) in zip(choices,controls,strict=True):
            a,b=[sum(1<<indices[i] for i,v in enumerate(w) if z3.is_true(model.eval(v,model_completion=True)))
                 for w in (A,B)]
            residual ^= project(gf.lin(cols,a)&gf.lin(cols,b))
            masks.append([a,b])
        assert not residual
        data["masks"]=masks
    if status==z3.unknown:
        data["reason"]=solver.reason_unknown()
    return data

def capture(rows):
    xs=panel()
    one=(1<<len(xs))-1
    s=State.initial(xs)
    data=upper.upper_parts(rows)
    snap,terms={},{}
    for i,row in enumerate(rows[:upper.CUTS[-1]+1]):
        if i in upper.CUTS or (i>=upper.CUTS[0] and rows[i-1].startswith(("CCX ","HMR "))):
            snap[i]=[one]+[v for j,v in enumerate(s.q) if j!=24]
        if i in upper.UPPER:
            control=parse(row).wires[:2]
            terms[i]=s.q[control[0]]&s.q[control[1]]
        if data[i] is not None:
            s.step(parse(data[i]),one,{},track_phase=False)
    return snap,terms,len(xs)


def scan(snap,terms,lo,hi,timeout_ms,two):
    entries=[(i,cols) for i,cols in snap.items() if lo<=i<=hi]
    F={}
    refs=[]
    for i,cols in entries:
        for j,v in enumerate(cols):
            if gf.extend(F,v,1<<len(refs)) is None:
                refs.append([i,j])
    project=upper.projector(F)
    selected=[(i,v) for i,v in terms.items() if lo<=i<hi]
    target=reduce(int.__xor__,[v for i,v in selected])
    representatives={}
    for i,vecs in entries:
        A,_=gf.basis(vecs)
        chart=upper.canonical_vectors(A)
        representatives.setdefault(chart,(i,vecs))

    # Perform the linear membership test before constructing the SAT equations.
    local=[]
    for i,vecs in representatives.values():
        Q,_=gf.basis([project(a&b) for j,a in enumerate(vecs) for b in vecs[j:]])
        local.append((i,vecs,Q))
    answer=[]
    cases=[(None,0)]+(selected if len(selected)>=3 else [])
    if not two:
        candidates=((keep,p,((i,vecs,Q),)) for keep,p in cases for i,vecs,Q in local)
    else:
        candidates=((None,0,(left,right)) for h,left in enumerate(local) for right in local[h:])
    for keep,value,scope in candidates:
        delta=target^value
        residue=project(delta)
        space=scope[0][2]
        if len(scope)==2:
            space=space.copy()
            for v,_ in scope[1][2].values():
                gf.extend(space,v,0)
        if upper.projector(space)(residue):
            continue
        actual=[v for _,v,_ in scope]
        result=factor(actual,project,residue,timeout_ms)
        result.update({"retained":keep,"cuts":[i for i,_,_ in scope]})
        if result["status"] in ("sat","free"):
            restored=delta
            for v,(a,b) in zip(actual,result["masks"],strict=True):
                restored^=gf.lin(v,a)&gf.lin(v,b)
            result["free_mask"]=gf.solve(F,restored)
        answer.append(result)
    return {"window":[lo,hi],"sample_results":answer,"linear_terms":refs}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",required=True,type=Path)
    cli.add_argument("--timeout-ms",type=int,default=3500)
    cli.add_argument("--two",action="store_true")
    args=cli.parse_args()
    _,rows=tape(FLEX/"flex36.kmb",FLEX_SHA)
    snap,terms,n=capture(rows)
    checks=[]
    windows=[(16078,16175),(16078,16205),(16117,16205)]
    if not args.two:
        windows.extend([(16117,16175),(16146,16205)])
    for lo,hi in windows:
        item=scan(snap,terms,lo,hi,args.timeout_ms,args.two)
        checks.append(item)
        print(item["window"],[r["status"] for r in item["sample_results"]],flush=True)
    answer={"samples":n,"limits_ms_per_query":args.timeout_ms,"two_unrestricted_products":args.two,"checks":checks}
    args.receipt.write_text(json.dumps(answer,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
