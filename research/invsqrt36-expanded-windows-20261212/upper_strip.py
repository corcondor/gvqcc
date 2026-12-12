"""Search a delayed upper CSA update across two to seven interior rows."""

import argparse
from functools import reduce
from itertools import combinations
import json
from pathlib import Path

import csa_search as gf
from build_csa import FLEX, FLEX_SHA, tape
from spectator import State, panel, parse


# Each row stores its high carry by XOR into q24. Lower carries do not read q24
# before the turnaround at 16205.
CUTS = (15961, 16000, 16039, 16078, 16117, 16146, 16175, 16205)
UPPER = (15976, 16015, 16054, 16094, 16133, 16162, 16191)


def upper_parts(rows):
    """Check and omit the upper nonlinear update, preserve its affine terms."""
    modified = rows.copy()
    delete = set()
    for i in UPPER:
        op, a, b, dst = rows[i].split()
        assert op == "CCX"
        delete.add(i)
        if dst == "q24":
            continue
        assert dst == "q15"
        m = rows[i+5].split()
        assert len(m) == 3 and m[:2] == ["HMR","q15"]
        assert rows[i+2].startswith("CX ") and rows[i+2].endswith(" q24")
        assert rows[i+3] == "CX q15 q24"
        assert rows[i+1] == rows[i+4] == "CX q7 q15"
        assert rows[i+6] in (f"CZ {a} {b} if {m[2]}", f"CZ {b} {a} if {m[2]}")
        delete.update((i+1,i+4,i+5,i+6))
        modified[i+3] = "CX q7 q24"
    assert all("q24" not in row.split()[:-1] for i, row in enumerate(modified[CUTS[0]:CUTS[-1]],CUTS[0])
               if i not in delete)
    return [None if i in delete else v for i,v in enumerate(modified)]


def projector(space):
    rows = [(k - 1,space[k][0]) for k in sorted(space,reverse=True)]
    def project(value):
        for k, row in rows:
            if value >> k & 1:
                value ^= row
        return value
    return project


def canonical_vectors(space):
    result = []
    for k in sorted(space):
        value = space[k][0]
        for previous in reversed(result):
            if value >> (previous.bit_length()-1) & 1:
                value ^= previous
        result.append(value)
    return tuple(result)


def find_factor(local, project, residue):
    # This enumerates all surviving right factors for a first factor on one
    # or two physical wires. Constant terms already belong to free_basis.
    wire = local[1:]
    possibilities = wire + [a ^ b for a,b in combinations(wire,2)]
    left_forms = [1 << i for i in range(1,len(local))]
    left_forms += [a ^ b for a,b in combinations(left_forms,2)]
    for a, a_mask in zip(possibilities,left_forms,strict=True):
        if not a:
            continue
        B,_ = gf.basis([project(a & col) for col in local])
        b_mask = gf.solve(B,residue)
        if b_mask is not None:
            return (a_mask,b_mask)
    return None


def screen_group(snapshots, products, lo, hi):
    entries=[(i,snapshots[i]) for i in sorted(snapshots) if lo<=i<=hi]
    free_refs=[]
    F={}
    for cut,cols in entries:
        for j,v in enumerate(cols):
            hit=gf.extend(F,v,1 << len(free_refs))
            if hit is None:
                free_refs.append([cut,j])
    target = reduce(int.__xor__,[v for index,v in products if lo<=index<hi],0)
    project = projector(F)
    residue = project(target)
    answer={"window":[lo,hi],"old_paid":len([i for i,v in products if lo<=i<hi]),
            "free_dimension":len(F),"basis_cuts":len(entries),
            "free_fit":not residue}
    spaces=[]
    cached=set()
    hits=[]
    feasible=0
    if not residue:
        answer["solution"]={"kind":"free","affine_terms":free_refs,"affine_mask":gf.solve(F,target)}
        return answer
    for cut,cols in entries:
        B,_=gf.basis([project(a&b) for i,a in enumerate(cols) for b in cols[i:]])
        signature=canonical_vectors(B)
        if signature not in cached:
            cached.add(signature)
            spaces.append((cut,cols,B))
        if projector(B)(residue)==0:
            feasible+=1
            candidate=find_factor(cols,project,residue)
            if candidate is not None:
                a,b=candidate
                pending=target^(gf.lin(cols,a)&gf.lin(cols,b))
                hits.append({"cut":cut,"factor_masks":[a,b],"affine_mask":gf.solve(F,pending)})
    answer["distinct_quadratic_images"]=len(spaces)
    answer["one_product_linear_possible_cuts"]=feasible
    if hits:
        answer["solution"]={"kind":"one_product","affine_terms":free_refs,"witnesses":hits[:4]}
        return answer

    # Leave one actual high carry in place and use one new gate. This is
    # cheaper than the parent for groups of at least three rows.
    pairs=0
    real=[]
    if answer["old_paid"]>=3:
        for pc,original in products:
            if not lo<=pc<hi:
                continue
            missing=project(target^original)
            for cut,cols,Q in spaces:
                if projector(Q)(missing):
                    continue
                pairs+=1
                hypothesis=find_factor(cols,project,missing)
                if hypothesis is not None:
                    a,b=hypothesis
                    delta=target^original^(gf.lin(cols,a)&gf.lin(cols,b))
                    real.append({"retained_high_gate":pc,"new_high_gate":cut,
                                 "factor_masks":[a,b],"affine_mask":gf.solve(F,delta)})
    answer["existing_plus_general_linear_possible_pairs"]=pairs
    if answer["old_paid"]>=3:
        possible_pairs = 0
        for i,(_,_,left) in enumerate(spaces):
            for _,_,right in spaces[i:]:
                both = left.copy()
                for value, _ in right.values():
                    gf.extend(both,value,0)
                possible_pairs += projector(both)(residue)==0
        answer["arbitrary_two_quadratic_updates_linear_possible_pairs"] = possible_pairs
    if real:
        answer["solution"]={"kind":"existing_plus_new","affine_terms":free_refs,"witnesses":real[:4]}
    return answer


def run(rows):
    xs=panel()
    one=(1<<len(xs))-1
    s=State.initial(xs)
    altered=upper_parts(rows)
    snapshots={}
    observed=[]
    for at,row in enumerate(rows[:CUTS[-1]+1]):
        if at in CUTS or (at>=CUTS[0] and (rows[at-1].startswith(("CCX ","HMR "))) ):
            assert len(s.stack)==1
            snapshots[at]=[one]+[v for k,v in enumerate(s.q) if k!=24]
        if at in UPPER:
            decoded=parse(row)
            controls=decoded.wires[:2]
            observed.append((at,s.q[controls[0]]&s.q[controls[1]]))
        if altered[at] is not None:
            s.step(parse(altered[at]),one,{},track_phase=False)
    results=[]
    for i,lo in enumerate(CUTS[:-2]):
        for hi in CUTS[i+2:]:
            evidence=screen_group(snapshots,observed,lo,hi)
            print(evidence["window"],evidence["old_paid"],
                  evidence.get("one_product_linear_possible_cuts"),bool(evidence.get("solution")),flush=True)
            results.append(evidence)
    return {"sample_xs":len(xs),"original_cutpoints":CUTS,"windows":results}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    _,rows=tape(FLEX/"flex36.kmb",FLEX_SHA)
    receipt=run(rows)
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
