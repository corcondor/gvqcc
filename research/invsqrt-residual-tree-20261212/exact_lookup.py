"""Apply residual phases only to input words in a finite defect set."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from phase_fit import INPUTS, PhaseRows
from residual_tree import Erasure, as_kmx, complete_basis, emit, prepare_basis, signatures, toggle


def prefix_cost(codes, width):
    return sum(len(np.unique(codes >> shift)) for shift in range(1, width))


def fingerprints(defects, input_width=22):
    """Find an injective short projection on the defects, leaving other inputs unconstrained."""
    rng = np.random.default_rng(18)
    best = None
    for _ in range(8192):
        forms = rng.integers(1, 1 << input_width, size=11).tolist()
        code = signatures(defects, forms)
        for width in (8, 9, 10, 11):
            cut = code & ((1 << width) - 1)
            if len(np.unique(cut)) == len(defects):
                selected = forms[:width]
                for ordered in (selected, selected[::-1]):
                    ids = signatures(defects, ordered)
                    key = (prefix_cost(ids, width) - width, width, sum(x.bit_count() for x in ordered))
                    if best is None or key < best[0]:
                        try:
                            complete_basis(ordered)
                        except AssertionError:
                            continue
                        best = key, ordered
                break
    if best is None:
        raise RuntimeError("The search found no independent, injective fingerprint")
    return best[1]


def lookup(entries, width, suffix_first, erase):
    """XOR sparse words into the suffix and sign wires using a shared binary trie."""
    targets = list(range(suffix_first, 24))

    def route(table, bit, flag):
        if not table:
            return []
        if bit < 0:
            assert len(table) == 1
            word = table[0][1]
            return [f"CX q{flag} q{w}" for i, w in enumerate(targets) if (word >> i) & 1]

        left = [(addr, word) for addr, word in table if not (addr >> bit) & 1]
        right = [(addr, word) for addr, word in table if (addr >> bit) & 1]
        if flag is None:
            return route(right, bit - 1, bit) + [f"X q{bit}"] + route(left, bit - 1, bit) + [f"X q{bit}"]

        child = 22 + width - bit
        assert 24 <= child < 36
        compute = f"CCX q{flag} q{bit} q{child}"
        cleanup = [compute] if erase is None else erase.product(flag, bit, child)
        if not right:
            return [f"X q{bit}", compute] + route(left, bit - 1, child) + cleanup + [f"X q{bit}"]
        if not left:
            return [compute] + route(right, bit - 1, child) + cleanup
        complement = f"CX q{flag} q{child}"
        return ([compute] + route(right, bit - 1, child) + [complement]
                + route(left, bit - 1, child) + [complement] + cleanup)

    return route(entries, width - 1, None)


def phase_patch(plan, erase=None):
    forms, entries = plan["forms"], plan["entries"]
    width = len(forms)
    suffix_first = width + plan.get("ignored_low_bits", 0)
    frame = prepare_basis(forms)
    first = lookup(entries, width, suffix_first, erase)
    literals = list(range(suffix_first, 22))
    flip = [f"X q{i}" for i in literals]
    scratch = list(range(25, 36))
    test = toggle(literals, 24, scratch, erase=erase)

    # Exactly one sign wire can be set. Both are restored by XORing the table again.
    phase = []
    for flag, delta in zip((22, 23), plan.get("palette", (3.5, -3.5)), strict=True):
        choose = f"CCX q24 q{flag} q25"
        angle = as_kmx(Fraction(str(delta)) * Fraction(2, 10**12))
        phase.extend([choose, f"Z_POW q25 {angle}"])
        phase.extend([choose] if erase is None else erase.product(24, flag, 25))

    if erase is None:
        untoggle = test[::-1]
    else:
        measure, coin = erase.measure(24)
        untoggle = [measure] + toggle(literals, 24, scratch, erase=erase, phase=coin)
    second = lookup(entries, width, suffix_first, erase)
    return frame + first + flip + test + phase + untoggle + flip + second + frame[::-1]


def widening(words, error, tolerance, bad, skipped):
    """Widen a defect to its whole dyadic interval when the phase constraints agree."""
    addresses = words >> skipped
    flagged = np.zeros(int(addresses[-1]) + 1, dtype=np.uint8)
    np.bitwise_or.at(flagged, addresses[bad], np.where(error[bad] < 0, 1, 2).astype(np.uint8))
    flags = flagged[addresses]
    if np.any(flagged == 3):
        raise ValueError("A widened interval needs opposite signs")
    if skipped == 0:
        palette = (3.5, -3.5)
    else:
        palette = []
        for cls in (1, 2):
            take = flags == cls
            lower = np.max((-tolerance - error)[take])
            upper = np.min((tolerance - error)[take])
            if lower > upper:
                raise ValueError("Widened intervals have no shared angle")
            palette.append(float((lower + upper) / 2))
    return addresses, flagged, flags, palette


def build_plan(trace, budget, skipped):
    rows = PhaseRows(trace)
    coeff = json.loads(budget.read_text())["original_selector"]["coefficients"]
    error = rows.residual(coeff[:31]) + coeff[31] * rows.q31
    bad = np.abs(error) > rows.tol
    words = np.arange(1, INPUTS + 1, dtype=np.uint32)
    addresses, flagged, flags, palette = widening(words, error, rows.tol, bad, skipped)
    blocks = np.flatnonzero(flagged).astype(np.uint32)
    forms = [r << skipped for r in fingerprints(blocks, 22-skipped)]
    basis = complete_basis(forms)
    assert basis[len(forms):len(forms)+skipped] == [1 << i for i in range(skipped)]
    suffix = basis[len(forms)+skipped:]
    width = len(suffix)
    fingerprint = signatures(words, forms)
    remainder = signatures(words, suffix)
    _, first = np.unique(addresses[bad], return_index=True)
    first = np.flatnonzero(bad)[first]
    answers = remainder[first] | (flags[first].astype(np.uint32) << width)
    entries = [[int(a), int(b)] for a, b in sorted(zip(fingerprint[first], answers))]
    table = np.zeros(1 << len(forms), dtype=np.uint32)
    table[fingerprint[first]] = answers
    routed = table[fingerprint]
    equal = (routed & ((1 << width) - 1)) == remainder
    sign = routed >> width
    corrected = equal & (sign != 0)
    assert np.array_equal(np.where(equal, sign, 0), flags)
    residual = error + palette[0] * (equal & (sign == 1)) + palette[1] * (equal & (sign == 2))
    margin = float(np.min(rows.tol - np.abs(residual)))
    assert margin > 0
    plan = dict(forms=forms, entries=entries, coefficients=coeff, rotations=34, min_margin=margin,
                palette=palette, ignored_low_bits=skipped, blocks=len(blocks), mandatory=int(bad.sum()),
                missed=int(np.count_nonzero(bad & ~corrected)), selected=int(corrected.sum()),
                positive=int(np.count_nonzero(corrected & (sign == 1))),
                negative=int(np.count_nonzero(corrected & (sign == 2))), suffix_width=width)
    plan["paid"] = sum(op.startswith("CCX ") for op in phase_patch(plan))
    plan["measured_paid"] = sum(op.startswith("CCX ") for op in phase_patch(plan, Erasure(2146)))
    return plan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    search = sub.add_parser("search")
    search.add_argument("trace", type=Path)
    search.add_argument("budget", type=Path)
    search.add_argument("plan", type=Path)
    search.add_argument("--ignored-low-bits", type=int, default=0, choices=range(9))
    compile_plan = sub.add_parser("emit")
    compile_plan.add_argument("parent", type=Path)
    compile_plan.add_argument("plan", type=Path)
    compile_plan.add_argument("out", type=Path)
    compile_plan.add_argument("--unitary", action="store_true")
    a = parser.parse_args()
    if a.mode == "search":
        plan = build_plan(a.trace, a.budget, a.ignored_low_bits)
        a.plan.write_text(json.dumps(plan, indent=2) + "\n", encoding="utf-8")
        print(json.dumps({k:v for k,v in plan.items() if k not in ("entries", "coefficients")}))
    else:
        plan = json.loads(a.plan.read_text())
        emit(a.parent, plan, a.out, not a.unitary, make_patch=lambda erase: phase_patch(plan, erase))


if __name__ == "__main__":
    main()
