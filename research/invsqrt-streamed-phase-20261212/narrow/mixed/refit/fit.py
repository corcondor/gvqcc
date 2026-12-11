"""Cutting-plane LP. Choose 96 or 120 columns. The 96-column variant
checks all x in exact integer ticks after snapping each solution. The
120-column comparator uses a floating-point screen, then polish.py checks
its selected solution in integer ticks before any reduction.
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

P = np.load("P.npy", mmap_mode="r")
tol = np.load("tol.npy")
err = np.load("err.npy")
angles = json.loads(Path("angles.json").read_text())


def matrix(ind, cols):
    return ((P[np.ix_(cols, ind >> 3)] >> (ind & 7).astype(np.uint8)) & 1).T


def tightest(m, k):
    return np.argpartition(m, k)[:k]


cand = np.array(
    [
        i
        for i, a in enumerate(angles)
        if a % (1 << 61) and i not in [67, 80, 93, 106, 119, 359, 774, 775, 805, 809]
    ]
)
n = int(sys.argv[1])
assert n in [96, 120]
initial = tightest(tol - abs(err), 512)
A = matrix(initial, cand).astype(float)
# Balance signs for the most constrained rows.
idx = abs(
    A.T
    @ (
        np.sign(err[initial])
        * np.exp(
            -((tol - abs(err))[initial] - min((tol - abs(err))[initial])) / (2**23)
        )
    )
) / np.sqrt(1 + A.sum(0))
cols = cand[np.argsort(-idx)[:n]]
print("columns", cols, flush=True)
M = np.zeros((n, len(err)), dtype=np.int8 if n == 96 else np.float32)
for i, k in enumerate(cols):
    M[i] = np.unpackbits(P[k], bitorder="little", count=len(err))
work = initial.copy()
delta = np.zeros_like(err)
best = 0
for it in range(32):
    base = M[:, work].T.astype(float)
    y = err[work]
    t = tol[work]
    mat = np.c_[np.r_[base, -base], np.ones(2 * len(work))]
    U = 2**24
    sol = linprog(
        np.r_[np.zeros(n), -1.0],
        A_ub=mat,
        b_ub=np.r_[t - y, t + y] / U,
        bounds=[(-2, 2) if n == 96 else (-1, 1)] * n + [(0, None)],
        method="highs",
        options={"threads": 1},
    )
    assert sol.success, sol.message
    weights = np.rint(sol.x[:-1] * U).astype(np.int64)
    if n == 96:
        delta.fill(0)
        for a, b in zip(M, weights):
            if b != 0:
                np.add(delta, b, out=delta, where=a.view(bool))
    else:
        delta = np.rint(weights.astype(np.float32) @ M).astype(np.int64)
    margin = tol - abs(err + delta)
    val = margin.min()
    print(it, len(work), val, round(sol.x[-1] * U), flush=True)
    if val > best:
        best = val
        Path(f"delta{n}.json").write_text(
            json.dumps(
                {int(i): int(v) for i, v in zip(cols, weights) if v}, sort_keys=True
            )
        )
    if val > sol.x[-1] * U - (n if n == 96 else 200):
        break
    new = tightest(margin, 80 if n == 96 else 256)
    work = np.union1d(work, new[margin[new] < sol.x[-1] * U - n])
