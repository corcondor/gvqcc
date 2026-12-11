"""Screen Taylor and Chebyshev-basis repairs on full blocks around the defects."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from phase_fit import INPUTS, PhaseRows


MODELS = ("constant", "taylor1", "taylor2", "minimax1", "minimax2")


def constant_fit(error, tolerance, fixed=0):
    error = error + fixed
    lower = float(np.max(-tolerance - error))
    upper = float(np.min(tolerance - error))
    return (upper - lower) / 2


def minimax(z, error, tolerance, degree):
    """Maximize the absolute slack of all points using Chebyshev coordinates."""
    basis = np.polynomial.chebyshev.chebvander(z, degree)
    matrix = np.column_stack((np.concatenate((basis, -basis)), np.ones(2 * len(z))))
    fit = linprog(np.r_[np.zeros(degree + 1), -1.0], A_ub=matrix,
                  b_ub=np.r_[tolerance - error, tolerance + error],
                  bounds=[(None, None)] * (degree + 2), method="highs")
    if not fit.success:
        raise RuntimeError(fit.message)
    observed = np.min(tolerance - np.abs(error + basis @ fit.x[:-1]))
    return float(observed)


def evaluate(x, error, tolerance):
    a, b = x[[0, -1]].astype(float)
    if a == b:
        margin = constant_fit(error, tolerance)
        return (margin,) * len(MODELS)
    center, radius = (a + b) / 2, (b - a) / 2
    t = x - center
    raw_slope = ((b ** -0.5 - a ** -0.5) * 1e12 + (error[-1] - error[0])) / (b - a)
    taylor1 = (-0.5e12 * center ** -1.5 - raw_slope) * t
    taylor2 = taylor1 + 0.375e12 * center ** -2.5 * t**2
    z = t / radius
    return (constant_fit(error, tolerance), constant_fit(error, tolerance, taylor1),
            constant_fit(error, tolerance, taylor2), minimax(z, error, tolerance, 1),
            minimax(z, error, tolerance, 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("budget", type=Path)
    parser.add_argument("output", type=Path)
    a = parser.parse_args()
    rows = PhaseRows(a.trace)
    coeff = json.loads(a.budget.read_text())["original_selector"]["coefficients"]
    residual = rows.residual(coeff[:31]) + coeff[31] * rows.q31
    defects = np.flatnonzero(np.abs(residual) > rows.tol) + 1
    result = {}
    for size in (16, 27, 32, 64, 81, 128):
        blocks = []
        for start in np.unique((defects // size) * size):
            first, end = max(start, 1), min(start + size, INPUTS + 1)
            section = slice(first - 1, end - 1)
            margins = evaluate(np.arange(first, end), residual[section], rows.tol[section])
            blocks.append(dict(first=int(first), last=int(end-1), defects=int(np.count_nonzero(
                        (defects >= first) & (defects < end))), margins=dict(zip(MODELS, margins, strict=True))))
        result[size] = dict(blocks=len(blocks), full_repairs={
            model: sum(block["margins"][model] >= 0.25 for block in blocks) for model in MODELS},
            defects_covered={model: sum(block["defects"] for block in blocks
                                        if block["margins"][model] >= 0.25) for model in MODELS},
            blocks_detail=blocks)
    a.output.write_text(json.dumps(dict(min_margin_picoturn=0.25, defects=len(defects),
                                        results=result), indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k:{f:v for f,v in data.items() if f != "blocks_detail"} for k,data in result.items()}))


if __name__ == "__main__":
    main()
