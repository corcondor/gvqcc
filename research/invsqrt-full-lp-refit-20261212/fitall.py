"""Cutting-plane LP over chosen rotation columns: maximize min_x tol - |err + sum w_j P_j|.
Usage: fitall.py NCOLS BOUND_TICKS OUT.json"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
P = np.load("P.npy", mmap_mode="r"); tol = np.load("tol.npy"); err = np.load("err.npy")
angles = json.load(open("angles.json"))
N = len(err)
ncol = int(sys.argv[1]); bound = float(sys.argv[2]); out = sys.argv[3]
def tight(m, k): return np.argpartition(m, k)[:k]
cand = np.array([i for i, a in enumerate(angles) if a % (1 << 61)])
margin0 = tol - np.abs(err)
initial = tight(margin0, 1024)
def cols_at(rows, cols):
    return ((P[np.ix_(cols, rows >> 3)] >> (rows & 7).astype(np.uint8)) & 1).T
A = cols_at(initial, cand).astype(float)
wgt = np.sign(err[initial]) * np.exp(-(margin0[initial] - margin0[initial].min()) / 2**24)
score = np.abs(A.T @ wgt) / np.sqrt(1 + A.sum(0))
order = np.argsort(-score)
cols = cand[order[:ncol]] if ncol < len(cand) else cand
n = len(cols)
print("columns", n, flush=True)
M = np.zeros((n, N), dtype=np.int8)
for i, k in enumerate(cols):
    M[i] = np.unpackbits(P[k], bitorder="little", count=N)
work = initial.copy(); best = margin0.min(); bestw = None
U = 2**24
for it in range(60):
    base = M[:, work].T.astype(float); y = err[work].astype(float); t = tol[work].astype(float)
    mat = np.c_[np.r_[base, -base], np.ones(2 * len(work))]
    sol = linprog(np.r_[np.zeros(n), -1.0], A_ub=mat, b_ub=np.r_[t - y, t + y] / U,
                  bounds=[(-bound / U, bound / U)] * n + [(0, None)], method="highs")
    assert sol.success, sol.message
    w = np.rint(sol.x[:-1] * U).astype(np.int64)
    delta = np.zeros(N, dtype=np.int64)
    for a, b in zip(M, w):
        if b: np.add(delta, b, out=delta, where=a.view(bool))
    margin = tol - np.abs(err + delta)
    val = int(margin.min()); lp = sol.x[-1] * U
    print(it, len(work), val, round(lp), flush=True)
    if val > best:
        best = val; bestw = w.copy()
        Path(out).write_text(json.dumps({int(i): int(v) for i, v in zip(cols, w) if v}, sort_keys=True))
    if val > lp - n: break
    new = tight(margin, 200)
    work = np.union1d(work, new[margin[new] < lp - n])
print("best", best)
