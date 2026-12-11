"""Evaluate the parent-angle selector and its break-even thresholds."""

import json
import math
from pathlib import Path

import numpy as np


def data():
    z = np.load("fixed.npz")
    return z["off"], z["on"], z["tol"], z["prior"]


def rotation_cost(k, margin):
    return k * (0.56 * math.log2(k / (math.pi * margin)) + 5.3) / 4


def report():
    folder = Path(__file__).resolve().parent
    ref = json.loads((folder / "ref75.json").read_text())
    fused = json.loads((folder / "fused.1.json").read_text())
    base, merged, t, old = data()

    def counts(m):
        slack = math.ceil(m * 2**64)
        on = abs(base) > t - slack
        off = abs(merged) > t - slack
        return dict(
            margin=m,
            on=int(on.sum()),
            off=int(off.sum()),
            conflicts=int((on & off).sum()),
            free=int((~(on | off)).sum()),
            change_up=int((on & (old == 0)).sum()),
            change_down=int((off & (old == 1)).sum()),
        )

    original = ref["rotation_eps"] * 33 / math.pi
    actual = fused["rotation_eps"] * 32 / math.pi
    saved = rotation_cost(33, original) - rotation_cost(32, original)
    feasible = min(t - np.minimum(abs(base), abs(merged))) / 2**64
    checks = {}
    for c in range(9):
        threshold = original * 2 ** ((c - saved) / (32 * 0.56 / 4))
        checks[c] = counts(threshold)
    extra = rotation_cost(32, actual) - rotation_cost(33, original)
    return dict(
        original_margin=original,
        score_parent=ref["score"],
        fixed_sum_ideal_margin=float(feasible),
        fixed_sum_at_zero=counts(0),
        fixed_sum_at_parent_margin=counts(original),
        saved_with_same_margin=saved,
        break_even_by_added_paid=checks,
        fused_margin=actual,
        fused_synthesis_increase_in_toffolis=extra,
        cost_without_selector_same_paid_T=ref["score"] + 36 * extra,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
