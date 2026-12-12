"""Permit all later free signs while screening a changed carry boundary."""

import argparse
import json
from pathlib import Path

from carry_joint import WIRES, extract, make_basis
from probe import add, columns, inputs, parse, solve, tape
from temporal import signs_basis


def observe(ambient, q, full, changed=None):
    basis = ambient.copy()
    for _, column in columns(q, full, changed):
        add(basis, column)
    return basis


def audit(parent, count):
    _, body = tape(parent)
    panel = inputs(count)
    original, new, full, _ = extract(body, panel)
    uses = [i for i,row in enumerate(body) if "b1407" in row.split()]
    assert uses == [16049, 16094, 16096, 16150, 16151, 16152]
    assert all(body[i].split()[0] in {"Z", "CZ"} for i in uses[1:])
    future, _, _, _, _ = signs_basis(list(map(parse,body)), panel, 16050, None, None)
    base = [0 if i in WIRES else x for i,x in enumerate(new)]
    forms = [0]
    for i in WIRES:
        forms += [a^new[i] for a in forms]
    r, f = original[6], original[9]
    restored = base.copy()
    restored[6] = r
    last_span = observe(future, restored, full)
    rows = []
    for g2 in range(1,8):
        last_free = solve(last_span, forms[g2]^f^full) is not None
        live = base.copy()
        live[9] = forms[g2]
        qb, _ = make_basis(live, full)
        for g1 in range(1,8):
            if g1 == g2:
                continue
            restore = solve(qb, forms[g1]^r) is not None
            if not (restore or last_free):
                continue
            mid = observe(last_span, [r if i==6 else a for i,a in enumerate(live)], full, {9})
            before = [forms[g1] if i==6 else a for i,a in enumerate(live)]
            early_span = observe(mid, before, full, {6,9})
            first = [g0 for g0 in range(1,8) if g0 not in (g1,g2,g1^g2)
                     and solve(early_span, forms[g0]) is not None]
            rows.append(dict(g1=g1,g2=g2,data_quadratic=restore,last_free=last_free,first_options=first))
    return dict(inputs=len(panel),future_sign_rank=len(future),ordered_survivor_pairs=42,
                rows=rows, viable=sum(p["data_quadratic"] and p["last_free"] and bool(p["first_options"])
                                      for p in rows))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent",type=Path)
    p.add_argument("report",type=Path)
    p.add_argument("--samples",type=int,default=24576)
    a=p.parse_args()
    data=audit(a.parent,a.samples)
    a.report.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(data))


if __name__=="__main__":
    main()
