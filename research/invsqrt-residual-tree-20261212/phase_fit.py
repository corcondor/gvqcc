"""Absolute-margin fitting on the pinned InvSqrt phase predicates."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


INPUTS = 3_133_452
UNITS_PER_PICOTURN = 2**64 / 1e12
PARENT = "b0be5e29e509ef3fdca1c406c3a96380d100991e428f612f15c35718abb9f6d1"
REMOVED = (10817, 11362)
PARENT_PAID = 1432.25
PARENT_T = 4.5
SCORE_TARGET = 60073.74452


class PhaseRows:
    def __init__(self, source):
        self.domain = json.loads((source / "selector-domain.json").read_text())
        self.pcs = json.loads((source / "selector-rotation-bits.json").read_text())
        self.removed = self.domain["rotation_pcs"]
        assert tuple(self.removed) == REMOVED
        self.preserved = [pc for pc in self.pcs if pc not in self.removed]
        self.positions = np.array([self.pcs.index(pc) for pc in self.preserved], dtype=np.uint64)
        assert len(self.preserved) == 31 and self.domain["parent_sha256"] == PARENT
        self.trace = np.load(source / "selector-domain.npy", mmap_mode="r")
        self.bits = np.memmap(source / "selector-rotation-bits.bin", mode="r", dtype="<u8", shape=(INPUTS,))
        assert len(self.trace) == INPUTS
        self.base = self.trace["error0"] / UNITS_PER_PICOTURN
        self.tol = self.trace["tolerance"] / UNITS_PER_PICOTURN
        self.q31 = (self.trace["activated"] >> 1).astype(np.uint8)
        for i, pc in enumerate(self.removed):
            assert np.array_equal((self.bits >> self.pcs.index(pc)) & 1, (self.trace["activated"] >> i) & 1)
        self.bytes = self.bits.view(np.uint8).reshape(INPUTS, 8)
        self.byte_bits = (np.arange(256, dtype=np.uint8)[:, None] >> np.arange(8, dtype=np.uint8)) & 1

    def residual(self, coefficients):
        """Evaluate the base plus the other 31 angle changes by exact bit indexing."""
        weights = np.zeros(40)
        weights[self.positions] = coefficients
        lookup = self.byte_bits @ weights.reshape(5, 8).T
        out = self.base.copy()
        for j in range(5):
            out += lookup[self.bytes[:, j], j]
        return out

    def matrix(self, subset):
        return ((self.bits[subset, None] >> self.positions) & 1).astype(np.float64)


def synthesized_score(rotations, margin, paid=PARENT_PAID, native_t=PARENT_T):
    if margin <= 0:
        return math.inf
    epsilon = math.pi * margin * 1e-12 / rotations
    synth_t = rotations * (0.56 * math.log2(1 / epsilon) + 5.3)
    return 36 * (paid + (native_t + synth_t) / 4)


def solve(rows, low, high, *, theta=(-100., 0.), extras=(), overlap=False, iterations=50):
    """Fit absolute margin using separate selectors for the lower and upper edges."""
    initial = np.minimum(rows.tol - rows.base, rows.tol + rows.base)
    chosen = np.union1d(np.arange(0, INPUTS, 1297), np.argpartition(initial, 2047)[:2048])
    chosen = np.union1d(chosen, np.arange(32))
    n = 32 + len(extras)
    objective = np.r_[np.zeros(n), -1.]
    bounds = [(-10_000., 10_000.)] * 31 + [theta] + [box for _, _, box in extras] + [(None, None)]
    for step in range(iterations):
        bits = rows.matrix(chosen)
        upper = np.column_stack((bits, high[chosen], *[hi[chosen].astype(float) for _, hi, _ in extras]))
        lower = np.column_stack((-bits, -low[chosen].astype(float), *[-lo[chosen].astype(float) for lo, _, _ in extras]))
        a = np.column_stack((np.concatenate((upper, lower)), np.ones(2 * len(chosen))))
        rhs = np.r_[rows.tol[chosen] - rows.base[chosen], rows.tol[chosen] + rows.base[chosen]]
        if overlap:
            constraint = np.zeros(n + 1)
            constraint[31], constraint[-1] = -1, 2
            a = np.vstack((a, constraint))
            rhs = np.r_[rhs, 2 * rows.tol.min()]
        fit = linprog(objective, A_ub=a, b_ub=rhs, bounds=bounds, method="highs",
                      options={"dual_feasibility_tolerance": 1e-7, "primal_feasibility_tolerance": 1e-7})
        if not fit.success:
            raise RuntimeError(fit.message)
        base = rows.residual(fit.x[:31])
        lower_value = base + fit.x[31] * low
        upper_value = base + fit.x[31] * high
        for (lo, hi, _), scale in zip(extras, fit.x[32:-1], strict=True):
            lower_value += scale * lo
            upper_value += scale * hi
        margin = np.minimum(rows.tol - upper_value, rows.tol + lower_value)
        if fit.x[-1] - margin.min() <= 5e-7:
            return fit.x[:-1], base, float(margin.min()), float(fit.x[-1]), step + 1
        added = np.argpartition(margin, 767)[:768]
        updated = np.union1d(chosen, added)
        if np.array_equal(chosen, updated):
            raise RuntimeError("Full-domain constraint generation stalled")
        chosen = updated
    raise RuntimeError("Full-domain constraint generation did not converge")


def budget(rows, destination):
    summary = {}
    zeros, ones = np.zeros_like(rows.q31), np.ones_like(rows.q31)
    for name, low, high, overlap in (
            ("original_selector", rows.q31, rows.q31, False),
            ("arbitrary_selector_relaxation", zeros, ones, False),
            ("overlapping_choices", zeros, ones, True)):
        coeff, raw, margin, upper, rounds = solve(rows, low, high, overlap=overlap)
        e0 = raw
        e1 = raw + coeff[31]
        achievable = rows.tol - np.minimum(abs(e0), abs(e1))
        no_gap = -coeff[31] <= 2 * (rows.tol.min() - upper)
        stats = dict(coefficients=coeff.tolist(), lower_margin=margin, lp_upper=upper,
                     both_choices_overlap_everywhere=bool(no_gap), actual_free_choice_margin=float(achievable.min()),
                     rounds=rounds, samples=INPUTS)
        for m in (0., 1., 3.18773279257, 5., 8., 12., 16.):
            previous = raw + coeff[31] * rows.q31
            alternative = raw + coeff[31] * (1 - rows.q31)
            needed = np.abs(previous) > rows.tol - m
            forbidden = np.abs(alternative) > rows.tol - m
            stats[f"margin_{m:g}"] = [int(needed.sum()), int(forbidden.sum()), int((needed & forbidden).sum())]
        if margin > 0:
            stats["optimistic_extra_paid_budget"] = (SCORE_TARGET - synthesized_score(32, upper)) / 36
        summary[name] = stats
        print(json.dumps({name: {k:v for k,v in stats.items() if k != "coefficients"}}), flush=True)
    destination.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


def one_sided(rows, frozen, destination):
    """Find a signed tail rotation, interpolating from the frozen circuit."""
    target = .35
    permit = np.ones_like(rows.q31)
    zero = np.zeros_like(permit)
    start = np.array(frozen["original_selector"]["coefficients"])
    current = rows.residual(start[:31]) + start[31] * rows.q31
    receipts = []
    for shift in (6., 8., -6., -8.):
        lo, hi = (permit, zero) if shift > 0 else (zero, permit)
        coeff, raw, limit, _, _ = solve(rows, rows.q31, rows.q31, extras=[(lo, hi, (shift, shift))])
        if limit < target:
            continue
        ending = raw + coeff[31] * rows.q31
        before = np.r_[rows.tol + current + shift*lo, rows.tol - current - shift*hi]
        after = np.r_[rows.tol + ending + shift*lo, rows.tol - ending - shift*hi]
        failing = before < target
        portion = float(np.max((target-before[failing])/(after[failing]-before[failing]))) if failing.any() else 0.
        fitted = start + (coeff[:32]-start) * min(1., portion+1e-5)
        err = rows.residual(fitted[:31]) + fitted[31]*rows.q31
        need = rows.tol-np.abs(err) < target
        forbid = rows.tol-np.abs(err+shift) < target
        assert not (need & forbid).any()
        receipts.append(dict(delta=shift, margin=target, fails=int(need.sum()), forbidden=int(forbid.sum()),
                             optimistic=limit, coefficients=fitted.tolist()))
    destination.write_text(json.dumps(receipts, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--profiles", type=Path)
    args = parser.parse_args()
    rows = PhaseRows(args.trace)
    budget(rows, args.output)
    if args.profiles:
        one_sided(rows, json.loads(args.output.read_text()), args.profiles)
