"""Compile only the constrained phase residuals into binary/ternary decisions."""

import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re

import kickmix as km
import numpy as np

from phase_fit import INPUTS, PARENT, REMOVED, PhaseRows, solve, synthesized_score


NEUTRAL = 1
POSITIVE = 2
NEGATIVE = 4


def parity(words, mask):
    return np.bitwise_count(words & np.uint32(mask)) & 1


def signatures(words, forms):
    codes = np.zeros(len(words), dtype=np.uint32)
    for mask in reversed(forms):
        codes = (codes << 1) | parity(words, mask)
    return codes


def candidate_projections(care_words, allowed, default, *, seeds=3):
    """Split contradictory syndromes before using another input parity."""
    atoms = [1 << i for i in range(22)]
    pair_forms = [x | y for i, x in enumerate(atoms) for y in atoms[:i]]
    for seed in range(seeds):
        rng = np.random.default_rng(seed + 913)
        masks = atoms + pair_forms + rng.choice(1 << 22, size=48, replace=False).tolist()
        tests = [(m, parity(care_words, m)) for m in masks if m]
        forms = []
        code = np.zeros(len(care_words), dtype=np.uint32)
        basis = {}
        resolved = 0
        for depth in range(13):
            size = 1 << depth
            best = None
            for mask, bit in tests:
                reduced = mask
                for lead, base in sorted(basis.items(), reverse=True):
                    if (reduced >> lead) & 1:
                        reduced ^= base
                if not reduced:
                    continue
                part = code | (bit.astype(np.uint32) << depth)
                table = np.full(2 * size, default, dtype=np.uint8)
                np.bitwise_and.at(table, part, allowed)
                bad = table == 0
                conflict_rows = int(bad[part].sum())
                # Prefer few mandatory output blocks. Tie ordering is reproducible.
                active = int(np.count_nonzero((table & NEUTRAL) == 0))
                key = (conflict_rows, active, mask.bit_count(), (mask * (seed + 1)) % 99991)
                if best is None or key < best[0]:
                    best = key, mask, reduced, part, table
            if best is None:
                break
            quality, mask, reduced, code, table = best
            basis[reduced.bit_length() - 1] = reduced
            forms.append(mask)
            if quality[0] == 0:
                yield tuple(forms), table
                resolved += 1
                if resolved == 3:
                    break


def clean_mcx_cost(controls, scratch=13):
    if controls <= 1:
        return 0
    if controls - 2 <= scratch:
        return 2 * controls - 3
    left = controls // 2
    return 2 * (clean_mcx_cost(left, scratch - 2) + clean_mcx_cost(controls - left, scratch - 2)) + 1


def select_tree(allowed, ternary):
    """Ternary tests use u+v, folding adjacent middle cofactors pointwise."""

    @lru_cache(maxsize=16384)
    def choose(raw, prefix):
        mask = np.frombuffer(raw, dtype=np.uint8)
        common = int(np.bitwise_and.reduce(mask))
        if common & NEUTRAL:
            return 0, (), 0
        if common:
            sign = POSITIVE if common & POSITIVE else NEGATIVE
            return clean_mcx_cost(prefix), ((sign, ()),), 0
        n = len(raw)
        assert n >= 2 and not np.any(mask == 0)
        bit = 1 << (n.bit_length() - 2)

        def assemble(arms, ternary_node):
            price = nary = 0
            clauses = []
            for tests, array in arms:
                cost, nested, used = choose(array, prefix + len(tests))
                price += cost
                nary += used
                clauses.extend((sign, tests + cond) for sign, cond in nested)
            return price, tuple(clauses), nary + ternary_node

        first = assemble(((((bit, 0),), raw[:bit]), (((bit, 1),), raw[bit:])), 0)
        if not ternary or bit < 2:
            return first
        lower = bit >> 1
        q0, q1, q2, q3 = np.split(mask, 4)
        middle = q1 & q2
        if np.any(middle == 0):
            return first
        folded = assemble(((((bit, 0), (lower, 0)), q0.tobytes()),
                           (((bit | lower, 1),), middle.tobytes()),
                           (((bit, 1), (lower, 1)), q3.tobytes())), 1)
        outer = q0 & q3
        if np.all(outer):
            paired = assemble(((((bit | lower, 0),), outer.tobytes()),
                               (((bit | lower, 1),), middle.tobytes())), 1)
            folded = min(folded, paired, key=lambda z: (z[0], len(z[1]), z[2]))
        return min(first, folded, key=lambda z: (z[0], len(z[1]), z[2]))

    return choose(allowed.tobytes(), 0)


def labels_for(clauses, width):
    words = np.arange(1 << width, dtype=np.uint32)
    labels = np.ones(len(words), dtype=np.uint8)
    for sign, condition in clauses:
        active = np.ones(len(words), dtype=bool)
        for mask, value in condition:
            active &= parity(words, mask) == value
        # Branches of the decision tree are disjoint.
        assert np.all(labels[active] == NEUTRAL)
        labels[active] = sign
    return labels


def phase_options(rows, profiles, frozen):
    scenarios = []
    for record in profiles:
        delta, margin = record["delta"], record["margin"]
        angles = np.array(record["coefficients"])
        error = rows.residual(angles[:31]) + angles[31] * rows.q31
        scenarios.append((angles, error, {POSITIVE if delta > 0 else NEGATIVE: delta}, margin))
    coeff = np.array(frozen["original_selector"]["coefficients"])
    base = rows.residual(coeff[:31]) + coeff[31] * rows.q31
    for delta in (2.5, 3.5, 5.):
        for margin in (0.125, 0.75):
            scenarios.append((coeff, base, {POSITIVE: delta, NEGATIVE: -delta}, margin))
    return scenarios


def search(rows, profiles, frozen, out):
    words = np.arange(1, INPUTS + 1, dtype=np.uint32)
    ranked = []
    comparisons = []
    for angles, error, palette, margin in phase_options(rows, profiles, frozen):
        flags = (np.abs(error) <= rows.tol - margin).astype(np.uint8)
        for code, delta in palette.items():
            flags |= (np.abs(error + delta) <= rows.tol - margin).astype(np.uint8) * code
        if np.any(flags == 0):
            continue
        default = sum(palette) | NEUTRAL
        care = flags != default
        needed = int(np.count_nonzero((flags & NEUTRAL) == 0))
        for forms, table in candidate_projections(words[care], flags[care], default):
            for mixed in (False, True):
                cost, clauses, ternary_nodes = select_tree(table, mixed)
                labels = labels_for(clauses, len(forms))
                assert np.all(table & labels)
                codes = signatures(words, forms)
                choice = labels[codes]
                assert np.all(flags & choice)
                repaired = error.copy()
                for code, delta in palette.items():
                    repaired[choice == code] += delta
                observed = float(np.min(rows.tol - np.abs(repaired)))
                rotations = 32 + len({sign for sign, _ in clauses})
                data = dict(coefficients=angles.tolist(), forms=forms, clauses=clauses,
                            palette=palette, ternary_nodes=ternary_nodes, ternary_permitted=mixed,
                            fixed_margin=margin, min_margin=observed, mandatory=needed,
                            care=int(care.sum()), selected=int(np.count_nonzero(choice != NEUTRAL)),
                            flat_paid=2 * cost, rotations=rotations)
                data["flat_cost"] = synthesized_score(rotations, observed, 1432.25 + 2 * cost)
                emitter = PhasePatch(forms, clauses, palette)
                patch = emitter.emit(shared=True)
                paid = sum(l.startswith("CCX ") for l in patch)
                data["paid"] = paid
                data["cost"] = synthesized_score(rotations, observed, 1432.25 + paid)
                ranked.append(data)
                comparisons.append({k:v for k,v in data.items() if k not in ("coefficients", "clauses", "forms")})
        if ranked:
            best = min(ranked, key=lambda d:d["cost"])
            print(json.dumps(dict(palette=palette, required=needed, best_score=best["cost"])), flush=True)
    if not ranked:
        raise RuntimeError("No collision-free candidate")
    witnesses = dict((k, min((d for d in ranked if d["ternary_permitted"] == allow), key=lambda d:d["cost"]))
                     for k, allow in (("binary", False), ("mixed", True)))
    actual_ternary = [d for d in ranked if d["ternary_nodes"]]
    if actual_ternary:
        witnesses["ternary_used"] = min(actual_ternary, key=lambda d:d["cost"])
    out.write_text(json.dumps(dict(winners=witnesses, screens=comparisons), indent=2)+"\n", encoding="utf-8")


def complete_basis(forms):
    """Extend independent parity rows to a basis of the raw 22-bit word."""
    basis = {}
    matrix = []
    for mask in (*forms, *(1 << i for i in range(22))):
        reduced = mask
        while reduced and reduced.bit_length() - 1 in basis:
            reduced ^= basis[reduced.bit_length() - 1]
        if reduced:
            basis[reduced.bit_length() - 1] = reduced
            matrix.append(mask)
    assert len(matrix) == 22 and tuple(matrix[:len(forms)]) == tuple(forms)
    return matrix


def prepare_basis(forms):
    """Compute the new coordinates in place with CNOTs and swaps."""
    matrix = complete_basis(forms)
    ops = []
    for i in range(22):
        j = next(k for k in range(i, 22) if (matrix[k] >> i) & 1)
        if i != j:
            matrix[i], matrix[j] = matrix[j], matrix[i]
            ops.append(f"SWAP q{i} q{j}")
        for k in range(22):
            if k != i and (matrix[k] >> i) & 1:
                matrix[k] ^= matrix[i]
                ops.append(f"CX q{i} q{k}")
    assert matrix == [1 << i for i in range(22)]
    return ops[::-1]


def control_frame(mask, value):
    wires = [j for j in range(22) if (mask >> j) & 1]
    assert 1 <= len(wires) <= 2
    pivot, *others = wires
    prefix = [f"CX q{j} q{pivot}" for j in others]
    if not value:
        prefix.append(f"X q{pivot}")
    return pivot, prefix


class Erasure:
    def __init__(self, coin):
        self.coin = coin

    def measure(self, wire):
        new = self.coin
        self.coin += 1
        return f"HMR q{wire} b{new}", new

    def product(self, a, b, wire):
        measurement, coin = self.measure(wire)
        return [measurement, f"CZ q{a} q{b} if b{coin}"]


def toggle(controls, output, scratch, erase=None, phase=None):
    n = len(controls)
    assert len({*controls, output, *scratch}) == n + len(scratch) + 1
    if n == 0:
        return [f"X q{output}" if phase is None else f"NEG if b{phase}"]
    if n == 1:
        return [f"CX q{controls[0]} q{output}" if phase is None else f"Z q{controls[0]} if b{phase}"]
    if n - 2 <= len(scratch):
        flag = controls[0]
        steps = []
        for bit, temp in zip(controls[1:-1], scratch):
            steps.append((flag,bit,temp))
            flag = temp
        work = [f"CCX q{a} q{b} q{c}" for a,b,c in steps]
        gate = f"CCX q{flag} q{controls[-1]} q{output}" if phase is None else f"CZ q{flag} q{controls[-1]} if b{phase}"
        cleanup = work[::-1] if erase is None else [op for a,b,c in reversed(steps) for op in erase.product(a,b,c)]
        return work + [gate] + cleanup
    a, b, *rest = scratch
    mid = n // 2
    left = toggle(controls[:mid], a, rest)
    right = toggle(controls[mid:], b, rest)
    return left + right + toggle([a,b], output, [], phase=phase) + right[::-1] + left[::-1]


def mark(conditions, output, scratch, shared, active=(), erase=None, phase=None):
    if shared and len(conditions) > 1 and len(scratch) > 11:
        groups = defaultdict(list)
        for path in conditions:
            if not path:
                return toggle(list(active), output, scratch, erase, phase)
            groups[path[0]].append(path[1:])
        ops = []
        for (mask, value), group in groups.items():
            if len(group) == 1:
                ops.extend(mark([((mask,value), *group[0])], output, scratch, False, active, erase, phase))
                continue
            q, setup = control_frame(mask, value)
            if not active:
                work = mark(group, output, scratch, shared, (q,), erase, phase)
                ops.extend(setup + work + setup[::-1])
            else:
                flag = scratch[0]
                compute = setup + toggle([active[0], q], flag, []) + setup[::-1]
                cleanup = compute[::-1] if erase is None else setup + erase.product(active[0], q, flag) + setup[::-1]
                ops.extend(compute + mark(group, output, scratch[1:], shared, (flag,), erase, phase) + cleanup)
        return ops
    ops = []
    for tests in conditions:
        literal, setups = [], []
        for mask, value in tests:
            pin, prep = control_frame(mask, value)
            literal.append(pin)
            setups.extend(prep)
        ops.extend(setups + toggle([*active, *literal], output, scratch, erase, phase) + setups[::-1])
    return ops


def as_kmx(value):
    ratio = Fraction(value)
    with localcontext() as ctx:
        ctx.prec = 145
        return format(Decimal(ratio.numerator) / Decimal(ratio.denominator), "f")


class PhasePatch:
    def __init__(self, forms, clauses, palette):
        self.forms = forms
        self.clauses = [(sign, tuple(map(tuple, path))) for sign, path in clauses]
        self.palette = palette

    def emit(self, shared, erase=None):
        frame = prepare_basis(self.forms)
        ops = []
        for sign, delta in self.palette.items():
            paths = [tests for action, tests in self.clauses if action == sign]
            if not paths:
                continue
            scratch = list(range(23,36))
            work = mark(paths, 22, scratch, shared, erase=erase)
            angle = as_kmx(Fraction(str(delta)) * Fraction(2, 10**12))
            ops.extend(work + [f"Z_POW q22 {angle}"])
            if erase is None:
                ops.extend(work[::-1])
            else:
                measure, coin = erase.measure(22)
                ops.append(measure)
                ops.extend(mark(paths, 22, scratch, shared, erase=erase, phase=coin))
        return frame + ops + frame[::-1]


def emit(parent, model, out, measured=False, make_patch=None):
    assert hashlib.sha256(parent.read_bytes()).hexdigest() == PARENT
    source = km.Circuit.from_file(str(parent), format="kmb")
    header, body = [], []
    for l in str(source).splitlines():
        if l.startswith(("REGISTER ", "APPEND_TO_REGISTER ")):
            header.append(l)
        elif l.strip():
            body.append(l)
    assert len(source) == len(body)
    first, last = REMOVED
    rotations = [i for i, op in enumerate(body) if op.startswith("Z_POW ") and " if " not in op
                 and Fraction(op.rsplit(maxsplit=1)[1]).denominator > 4]
    delta = dict(zip((pc for pc in rotations if pc not in REMOVED),
                     model["coefficients"][:31], strict=True))
    for pc in (*delta, first, last):
        assert body[pc].startswith("Z_POW ") and " if " not in body[pc], body[pc]
    for pc, adjustment in delta.items():
        prefix, angle = body[pc].rsplit(maxsplit=1)
        body[pc] = prefix + " " + as_kmx(Fraction(angle) + Fraction(str(adjustment)) * Fraction(2, 10**12))
    prefix, _ = body[last].rsplit(maxsplit=1)
    body[last] = prefix + " " + as_kmx(Fraction(str(model["coefficients"][31])) * Fraction(2, 10**12))
    del body[first]
    if measured:
        last_bit = max(int(bit) for op in body for bit in re.findall(r"\bb(\d+)\b", op))
        erasure = Erasure(last_bit+1)
    else:
        erasure = None
    if make_patch is None:
        palette = {int(sign): angle for sign, angle in model["palette"].items()}
        patch = PhasePatch(model["forms"], model["clauses"], palette).emit(shared=True, erase=erasure)
    else:
        patch = make_patch(erasure)
    c = km.Circuit("\n".join(header + body + patch) + "\n")
    assert c.num_qubits == source.num_qubits == 36
    c.to_file(str(out), format="kmb")
    receipt = dict(sha256=hashlib.sha256(out.read_bytes()).hexdigest(), parent=PARENT,
                   qubits=c.num_qubits, operations=len(c),
                   paid_extra=c.operation_statistics().num_toffoli_like-source.operation_statistics().num_toffoli_like,
                   rotations=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4),
                   min_margin_picoturn=model["min_margin"], measured_uncompute=measured,
                   patch_measurements=sum(op.startswith("HMR ") for op in patch))
    receipt["estimated_score"] = synthesized_score(receipt["rotations"], model["min_margin"],
                                                   1432.25+receipt["paid_extra"])
    assert receipt["rotations"] == model["rotations"]
    expected = model.get("measured_paid" if measured else "paid")
    assert expected is None or receipt["paid_extra"] == expected
    out.with_suffix(".build.json").write_text(json.dumps(receipt,indent=2)+"\n", encoding="utf-8")
    print(json.dumps(receipt), flush=True)


def refit(rows, plan, dest):
    winners = {}
    words = np.arange(1, INPUTS + 1, dtype=np.uint32)
    memo = {}
    for name, model in plan["winners"].items():
        forms, clauses = model["forms"], model["clauses"]
        choice = labels_for(clauses, len(forms))[signatures(words, forms)]
        key = choice.tobytes()
        signs = sorted({c for c,_ in clauses})
        if key not in memo:
            columns = [(choice == c).astype(np.uint8) for c in signs]
            ranges = [(0., 30.) if c == POSITIVE else (-30., 0.) for c in signs]
            a, _, m, _, _ = solve(rows, rows.q31, rows.q31, extras=[(col,col,bounds)
                                                                  for col,bounds in zip(columns,ranges,strict=True)])
            memo[key] = a,m
        a,m = memo[key]
        winners[name] = {**model, "coefficients":a[:32].tolist(), "min_margin":m,
                         "palette":dict(zip(signs, a[32:].tolist(), strict=True)),
                         "cost":synthesized_score(model["rotations"], m, 1432.25+model["paid"])}
        print(json.dumps(dict(variant=name, margin=m, coefficients=a[32:].tolist())), flush=True)
    dest.write_text(json.dumps(dict(winners=winners), indent=2)+"\n", encoding="utf-8")


def strict_control(rows, frozen, out):
    angles = np.array(frozen["original_selector"]["coefficients"])
    e = rows.residual(angles[:31]) + angles[31]*rows.q31
    bad = np.abs(e) > rows.tol
    flags = np.ones(1 << 22, dtype=np.uint8)
    flags[1:INPUTS+1][bad & (e > 0)] = NEGATIVE
    flags[1:INPUTS+1][bad & (e < 0)] = POSITIVE
    _, clauses, ternary_nodes = select_tree(flags, True)
    labels = labels_for(clauses, 22)[1:INPUTS+1]
    assert np.all(labels & flags[1:INPUTS+1])
    values = {POSITIVE:3.5, NEGATIVE:-3.5}
    margin = float(np.min(rows.tol-np.abs(e+3.5*(labels==POSITIVE)-3.5*(labels==NEGATIVE))))
    model = dict(forms=list(1 << i for i in range(22)), clauses=clauses, palette=values,
                 coefficients=angles.tolist(), mandatory=int(bad.sum()), selected=int(bad.sum()),
                 ternary_nodes=ternary_nodes, rotations=34, min_margin=margin)
    for measured in (False,True):
        emitted = PhasePatch(model["forms"], clauses, values).emit(shared=True, erase=Erasure(2146) if measured else None)
        n = sum(l.startswith("CCX ") for l in emitted)
        model["measured_paid" if measured else "paid"] = n
    out.write_text(json.dumps(dict(winners={"mixed":model}), indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k:v for k,v in model.items() if k not in ("clauses","coefficients","forms")}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    fit = sub.add_parser("search")
    fit.add_argument("trace", type=Path)
    fit.add_argument("budget", type=Path)
    fit.add_argument("profiles", type=Path)
    fit.add_argument("out", type=Path)
    build = sub.add_parser("emit")
    build.add_argument("parent", type=Path)
    build.add_argument("plan", type=Path)
    build.add_argument("variant", choices=("binary", "mixed", "ternary_used"))
    build.add_argument("out", type=Path)
    build.add_argument("--measured", action="store_true")
    polish = sub.add_parser("refit")
    polish.add_argument("trace", type=Path)
    polish.add_argument("plan", type=Path)
    polish.add_argument("out", type=Path)
    exact = sub.add_parser("strict")
    exact.add_argument("trace", type=Path)
    exact.add_argument("budget", type=Path)
    exact.add_argument("out", type=Path)
    a = parser.parse_args()
    if a.mode == "search":
        search(PhaseRows(a.trace), json.loads(a.profiles.read_text()), json.loads(a.budget.read_text()), a.out)
    elif a.mode == "refit":
        refit(PhaseRows(a.trace), json.loads(a.plan.read_text()), a.out)
    elif a.mode == "strict":
        strict_control(PhaseRows(a.trace), json.loads(a.budget.read_text()), a.out)
    else:
        plan = json.loads(a.plan.read_text())["winners"][a.variant]
        emit(a.parent, plan, a.out, a.measured)


if __name__ == "__main__":
    main()
