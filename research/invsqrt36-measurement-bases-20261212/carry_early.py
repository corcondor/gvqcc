"""Joint carry and three HMR sign equations while the second carry is still live."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from carry_joint import extract, make_basis, one_product
from probe import add, inputs, parse, solve, tape
from shared_ccz import remainder
from temporal import signs_basis


EARLY = 16036
WORK = (6,9,23,7)


def audit(parent, count, future):
    _, body = tape(parent)
    assert body[EARLY:EARLY+3] == ["CX q23 q7", "HMR q7 b1782", "CZ q23 q5 if b1782"]
    panel = inputs(count)
    old, encoded, full, _ = extract(body, panel, EARLY)
    r, F = old[6], old[9]
    base = [q if i not in WORK else 0 for i,q in enumerate(encoded)]
    tabs = [0]
    for i in WORK:
        tabs += [q^encoded[i] for q in tabs]
    off = {}
    if future:
        off, _, _, _, _ = signs_basis(list(map(parse,body)), panel, 16050, None, None)
    plain,_ = make_basis(base,full)
    # Separate a plain data column space from the phase span. Later signs can
    # correct a measurement but cannot feed a value calculation at this cut.
    side = off.copy()
    for value, _ in plain.values():
        add(side, value)
    side_names = [q for q in base if q] + [full]
    last = side.copy()
    for q in side_names:
        add(last,q&r)
    masks = range(1,16)
    last_directions = [g3 for g3 in masks if solve(last, tabs[g3]^F^full) is not None]
    phase_cache,data_cache = {},{}

    def phases(members, restored):
        key = (tuple(sorted(members)),restored)
        if key not in phase_cache:
            matrix = {}
            variables = [tabs[v] for v in members] + ([r] if restored else [])
            for v in variables:
                for q in side_names:
                    add(matrix,remainder(side,v&q))
            for a,b in combinations(variables,2):
                add(matrix,remainder(side,a&b))
            phase_cache[key] = matrix
        return phase_cache[key]

    rows, data_fits, full_fits = [],0,0
    for g3 in last_directions:
        last_two = phases([g3], True)
        for g2 in masks:
            if g2==g3 or solve(last_two,remainder(side,tabs[g2])) is None:
                continue
            plane = tuple(sorted((g2,g3,g2^g3)))
            bases = {0,*plane}
            if plane not in data_cache:
                data_env = base.copy()
                data_env[9],data_env[7] = tabs[g2],tabs[g3]
                data_cache[plane] = make_basis(data_env,full)[0]
            for g1 in masks:
                if g1 in bases or solve(data_cache[plane],r^tabs[g1]) is None:
                    continue
                data_fits += 1
                spans = phases([g2,g3,g1],False).copy()
                for v, _ in phases([g2,g3],True).values():
                    add(spans,v)
                outside = set(masks)-bases-{g1^u for u in bases}
                first = [i for i in sorted(outside) if solve(spans,remainder(side,tabs[i])) is not None]
                if first:
                    actual = base.copy()
                    actual[9],actual[7]=tabs[g2],tabs[g3]
                    recipe = one_product(actual,r^tabs[g1],full)
                    full_fits += recipe is not None
                    rows.append(dict(keep=[g1,g2,g3],first_garbage=first,data_product=recipe))
    return dict(inputs=len(panel),physical_cut=EARLY,future_sign_rank=len(off),
                last_directions=last_directions,quadratic_value_fits=data_fits,
                candidates_with_all_free_signs=rows,one_product_fits=full_fits)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent",type=Path)
    p.add_argument("report",type=Path)
    p.add_argument("--samples",type=int,default=24576)
    p.add_argument("--future-signs",action="store_true")
    a=p.parse_args()
    res=audit(a.parent,a.samples,a.future_signs)
    a.report.write_text(json.dumps(res,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({**res,"candidates_with_all_free_signs":len(res["candidates_with_all_free_signs"])}))


if __name__=="__main__":
    main()
