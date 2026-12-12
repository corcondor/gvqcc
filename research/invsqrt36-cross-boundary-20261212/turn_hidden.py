"""Check the cubic leading part of the first output with one auxiliary product."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from common import pinned, write_json
from csa_search import basis, extend, lin, solve, span
from turn_degree import fixed_external
from turn_pair import trajectory
from upper_strip import canonical_vectors, projector



def solve_digit(columns, target):
    table={}
    for value in columns:
        while value and value.bit_length() in table:
            value^=table[value.bit_length()]
        if value:
            table[value.bit_length()]=value
    while target and target.bit_length() in table:
        target^=table[target.bit_length()]
    return target==0


def hidden_planes(K, polynomial, q2, target):
    """Enumerate 2-planes of the cubic kernel that can supply the hidden AND."""
    reference=canonical_vectors(polynomial)
    coords,_=basis(reference)
    r=len(K)
    stride=len(reference)
    mask=(1<<stride)-1
    right=solve(coords,target)
    tensor=[]
    for a in K:
        row=[]
        for b in K:
            v=sum(solve(coords,q2(a&b&c))<<(stride*k) for k,c in enumerate(K))
            row.append(v)
        tensor.append(row)

    candidates=[]
    for a in range(1,1<<r):
        block=[lin(v,a) for v in tensor]
        vector=b=0
        for step in range(1,1<<r):
            toggle=step&-step
            b^=toggle
            vector^=block[toggle.bit_length()-1]
            if a<b<(a^b) and solve_digit(((vector>>(stride*j))&mask for j in range(r)),right):
                candidates.append((a,b))
    return candidates


def next_room(live, initial_matrix, target, output_axis, pairs, kernel):
    """Ignore the cost of the first output and ask whether any other direction fits D2."""
    base,_=basis([*live,target])
    base_projection=projector(base)
    source=initial_matrix.copy()
    for v in live:
        extend(source,target&v,0)
    source_projection=projector(source)
    candidates=[source_projection(y) for y in output_axis]
    rank0=len(basis(candidates)[0])
    assert rank0>0
    candidates_by_space={}
    for a,b in pairs:
        p=lin(kernel,a)&lin(kernel,b)
        candidates_by_space.setdefault(base_projection(p),p)
    if rank0<len(output_axis)-1:
        # The fixed source already contains a target direction independent
        # of the first output. It is quadratic in the current wire space.
        tested=len(candidates_by_space)
        admitted=tested
    else:
        admitted=0
        tested=0
        for p in list(candidates_by_space.values())[:48]:
            space,_=basis([source_projection(p&v) for v in [*live,target]])
            image=projector(space)
            delta=len(basis([image(y) for y in candidates])[0])
            admitted+=delta<rank0
            tested+=1
    return {"linear_hidden_planes":len(pairs),"distinct_hidden_directions":len(candidates_by_space),
            "tested_directions":tested,"next_direction_in_quadratic_span":admitted}


def decision(live, outputs, enumerate_kernels):
    affine,_=basis(live)
    active=[live[0]]
    kept={live[0].bit_length():(live[0],0)}
    for value in live[1:]:
        if extend(kept,value,0) is None:
            active.append(value)
    image,_=basis([projector(affine)(v) for v in outputs])
    axis=canonical_vectors(image)
    assert active[0]==live[0] and 0<len(axis)<=8

    rows2,_=basis([a&b for i,a in enumerate(active) for b in active[i:]])
    rows3=rows2.copy()
    for a,b,c in combinations(active[1:],3):
        extend(rows3,a&b&c,0)
    q2=projector(rows2)
    q3=projector(rows3)

    counts=Counter()
    data=[]
    for target in span(axis)[1:]:
        if q3(target):
            counts["degree_above_three"]+=1
            continue
        demanded=q2(target)
        if not demanded:
            counts["quadratic_allowed"]+=1
            continue
        _,directions=basis([q3(v&target) for v in active])
        assert directions[0]==1
        K=[lin(active,k) for k in directions[1:]]
        # All three factors of a single cubic must be in K because
        # a^2=a. Constant shifts contribute only terms in D2.
        polynomial,_=basis([q2(a&b&c) for a,b,c in combinations(K,3)])
        fit=solve(polynomial,demanded) is not None
        detail={"kernel_dimension":len(K),"cube_span_rank":len(polynomial),
                "necessary_condition_survives":fit}
        if fit and enumerate_kernels and len(K)<=10:
            choices=hidden_planes(K,polynomial,q2,demanded)
            detail.update(next_room(active,rows2,target,axis,choices,K))
        data.append(detail)
        counts["cube_span_fit" if fit else "no_cubic_factorization"]+=1
    return {"affine_dimension":len(affine),"local_output_rank":len(axis),
            "rank_D2":len(rows2),"rank_D3":len(rows3),"counts":dict(counts),"cubics":data}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("paired",type=Path)
    cli.add_argument("--receipt",required=True,type=Path)
    cli.add_argument("--enumerate-kernels",action="store_true")
    args=cli.parse_args()
    _,rows=pinned()
    raw=json.loads(args.paired.read_text(encoding="utf-8"))
    xs,chart=fixed_external(rows,16104,16602,16384)
    full=(1<<len(xs))-1
    evidence=[]
    for item in raw["checks"]:
        options=[r for r in item["repair_checks"] if r["bound"]=="rank_slack" and r["budget"]-r["rank"]==1]
        if not options:
            continue
        cuts=[r["cut"] for r in options]
        parent=trajectory(rows,xs,cuts,set())
        trial=trajectory(rows,xs,cuts,set(item["removed_instructions"]))
        for cut in cuts:
            result=decision([full,*trial[cut]],parent[cut],args.enumerate_kernels)
            evidence.append(dict(pair_group=item["group"],cut=cut,**result))
            print(cut,result["counts"],flush=True)
    write_json(args.receipt,{"external_chart":chart,"single_auxiliary_cases":evidence})


if __name__=="__main__":
    main()
