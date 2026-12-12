"""Re-encode the first carry, then solve its live data and both HMR signs jointly."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from probe import add, columns, inputs, parse, solve, tape, unpack, walk


ENTRY, RESUME, FIRST_CARRY, REPAIR = 15974, 15992, 16004, 16039
WIRES = (6, 9, 23)  # carry output, dirty F, first carry


def ramp(body, cut=REPAIR):
    assert body[ENTRY] == "HMR q23 b1403" and body[RESUME-1] == "POP_CONDITION"
    assert body[FIRST_CARRY:FIRST_CARRY+3] == ["CX q9 q6", "CCX q9 q6 q23", "CX q9 q23"]
    return (body[RESUME:FIRST_CARRY] + ["CX q23 q9", "CCX q9 q6 q23", "CX q9 q6"]
            + body[FIRST_CARRY+3:cut])


def extract(body, panel, cut=REPAIR):
    before = original = None
    for pc, _, q, b, scope, _ in walk(list(map(parse, body)), panel, {}, stop=cut+1):
        if pc == ENTRY:
            before = q.copy(), b.copy(), scope.copy()
        if pc == cut:
            original = q.copy()
    assert before is not None and original is not None
    full = (1 << len(panel))-1
    t = before[0][23]
    # On the support of t the first inverted flag is set.
    assert not (t & before[0][6])
    changed = None
    sequence = list(map(parse, ramp(body, cut) + ["NOP"]))
    for pc, _, q, _, _, _ in walk(sequence, panel, {}, checkpoint=before):
        if pc == len(sequence)-1:
            changed = q.copy()
    assert changed is not None
    assert [i for i,(a,b) in enumerate(zip(original,changed)) if a!=b] == [6,9]
    assert original[6] ^ changed[6] == t == original[9] ^ changed[9]
    assert t == ((changed[9] & changed[6]) ^ changed[9] ^ changed[23])
    return original, changed, full, t


def make_basis(values, full, quadratic=True):
    basis = {}
    names = []
    source = columns(values, full) if quadratic else [((), full), *[((i,), v) for i,v in enumerate(values)]]
    for term, v in source:
        if add(basis, v, 1 << len(names)):
            names.append(term)
    return basis, names


def add_columns(basis, names, cut, wires, full, limits):
    for name, value in columns(wires, full, limits):
        if add(basis, value, 1 << len(names)):
            names.append((cut, name))


def sign_and_data(old, live, full):
    base = live.copy()
    for i in WIRES:
        base[i] = 0
    ambient, ambient_labels = make_basis(base, full)
    original_carry, F = old[6], old[9]
    value = [0]
    for i in WIRES:
        value += [v ^ live[i] for v in value]

    receipts = []
    candidates = []
    for g2 in range(1,8):
        last = base.copy()
        last[6] = original_carry
        after, after_labels = make_basis(last, full)
        last_debt = value[g2] ^ F ^ full
        final = solve(after, last_debt)
        if final is None:
            continue
        for g1 in range(1,8):
            if g1 == g2:
                continue
            before = base.copy()
            before[6], before[9] = value[g1], value[g2]
            mid = last.copy()
            mid[9] = value[g2]
            initial_sign = ambient.copy()
            labels = [(0, term) for term in ambient_labels]
            add_columns(initial_sign, labels, 0, before, full, {6,9})
            early_rank = len(initial_sign)
            add_columns(initial_sign, labels, 1, mid, full, {6,9})
            possible = {}
            for g0 in range(1,8):
                if g0 in (g1,g2,g1^g2):
                    continue
                plan = solve(initial_sign, value[g0])
                if plan is not None:
                    possible[g0] = [labels[j] for j in unpack(plan)]
            controls = base.copy()
            controls[9] = value[g2]
            data = original_carry ^ value[g1]
            qb, _ = make_basis(controls, full)
            fit = solve(qb, data) is not None
            record = dict(g1=g1, g2=g2, last_terms=[after_labels[j] for j in unpack(final)],
                          first_measured=list(possible), early_phase_rank=early_rank,
                          all_phase_rank=len(initial_sign), data_quad=fit)
            if possible and fit:
                candidates.append((g1, g2, possible, controls, data, record["last_terms"]))
            receipts.append(record)
    return receipts, candidates


def one_product(controls, data, full):
    """One prescribed left factor gives an exact joint solve for the right factor and linear terms."""
    aff, terms = make_basis(controls, full, quadratic=False)
    if (hit := solve(aff,data)) is not None:
        return dict(left=0,right=0,affine=[terms[j] for j in unpack(hit)])
    live = [i for i,q in enumerate(controls) if q]
    forms = [1 << i for i in live]
    forms += [(1 << i) | (1 << j) for i,j in combinations(live, 2)]
    for form in forms:
        factor = 0
        for i in unpack(form):
            factor ^= controls[i]
        trial = aff.copy()
        for i in live:
            add(trial, factor & controls[i], 1 << (36+i+1))
        hit = solve(trial, data)
        if hit is not None:
            return dict(left=form, right=hit >> 37,
                        affine=[terms[j] for j in unpack(hit & ((1<<37)-1))])
    return None


def audit(parent, count, full_domain=False):
    _, body = tape(parent)
    if full_domain:
        import numpy as np
        from probe import DOMAIN
        panel = np.arange(1, DOMAIN+1, dtype=np.uint32)
    else:
        panel = inputs(count)
    old, live, full, t = extract(body, panel)
    if full_domain:
        before_three, after_three, _, _ = extract(body, panel, cut=16015)
        assert all(before_three[q] == after_three[q] for q in (23,7,15))
        return dict(inputs=len(panel), carry_cut=16015, carry_lines=[23,7,15],
                    old_s1_s2_s3_preserved=True, t_nonzero=t.bit_count(),
                    affected_lines=[6,9], free_sign_identity=True)
    receipts, formulas = sign_and_data(old, live, full)
    wins = []
    for g1,g2,possible,wires,data,last in formulas:
        product = one_product(wires,data,full)
        if product is not None:
            wins.append(dict(keep=[g1,g2], first=possible, restore=product, last=last))
    return dict(inputs=len(panel), t_nonzero=t.bit_count(), boundaries=[ENTRY,REPAIR],
                old_s1_s2_s3_preserved=True, affected_lines=[6,9], free_sign_identity=True,
                tested_sign_bases=receipts, feasible_quadratic=len(formulas), one_product=wins)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--samples",type=int,default=8192)
    cli.add_argument("--full-domain",action="store_true")
    a=cli.parse_args()
    r=audit(a.parent,a.samples,a.full_domain)
    a.output.write_text(json.dumps(r,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(r))


if __name__=="__main__":
    main()
