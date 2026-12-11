"""Rebuild the 32-angle correction from basis.npz and 11529.npy.
Run from the directory holding both files. All LP units are 10^-12 turns.
The floating-point screen is followed by exact KMB verification separately.
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse, random, json
from itertools import combinations
from pathlib import Path
from scipy.sparse import vstack, hstack, csc_matrix, diags
import numpy as np
from scipy.optimize import linprog

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--seed",
    type=int,
    help="Replay a single cover order. Use 2 to repeat the selected order.",
)
parser.add_argument("--output", type=Path, default=Path("search_result.json"))
args = parser.parse_args()
S = np.load("basis.npz")
A, L, w, err, tol = [S[k] for k in ["A", "L", "w", "err", "tol"]]
lost = np.array([16, 27])
assert tuple(L[lost]) == (10984, 11529)
k = np.array([j for j in range(len(L)) if j not in lost])
F = np.ascontiguousarray(A[:, k], dtype=np.float32)
r = err.copy()
for i in lost:
    r -= w[i] * 1e12 * A[:, i]


def lp(c, base=r, init=None, niter=60):
    """Maximize uniform margin while adding violating constraints."""
    if init is None:
        init = np.union1d(
            np.arange(0, len(err), 1205), np.argsort(tol - abs(base))[:500]
        )
    I = init
    for step in range(niter):
        mat = F[I].astype(float)
        if c is not None:
            mat = np.c_[mat, c[I]]
        C = np.c_[np.vstack([mat, -mat]), np.ones(len(I) * 2)]
        rhs = np.r_[tol[I] - base[I], tol[I] + base[I]]
        t = linprog(
            -np.eye(1, C.shape[1], C.shape[1] - 1)[0],
            C,
            rhs,
            bounds=(-1e4, 1e4),
            method="highs",
        )
        if not t.success:
            raise RuntimeError(t.message)
        h = t.x[:-1]
        m = t.x[-1]
        e = base + F @ h[: len(k)].astype(np.float32)
        if c is not None:
            e += c * h[-1]
        margins = tol - abs(e)
        if margins.min() > m - 1e-3:
            return m, h, I, e
        failed = np.flatnonzero(margins < m - 1e-3)
        if len(failed) > 500:
            failed = failed[np.argpartition(margins[failed], 500)[:500]]
        I = np.union1d(I, failed)
    return m, h, I, e


_, initial_weights, _, initial_errors = lp(A[:, 27])
state = dict(h=initial_weights, e=initial_errors)

goal = np.column_stack((A[:, k], A[:, 27]))


def solve(marg):
    """Sparse LP with soft inequalities in the direction a bit flip can repair.
    Refine the same active set by six iterations of inverse-slack weighting.
    """
    h = state["h"].copy()
    eps = 0.0001
    e = state["e"]
    I = np.argsort(tol - np.abs(e))[:350]
    for it in range(16):
        a = goal[I].astype(float)
        G = hstack(
            (
                vstack([csc_matrix(a), csc_matrix(-a)]),
                -vstack([diags(1.0 - A[I, 27]), diags(A[I, 27].astype(float))]),
            )
        )
        p = np.r_[tol[I] - marg - r[I], tol[I] - marg + r[I]]
        target = np.r_[np.zeros(len(h)), np.ones(len(I))]
        bounds = [(-1e4, 1e4)] * len(h) + [(0, 10)] * len(I)
        sol = linprog(target, G, p, bounds=bounds, method="highs")
        if not sol.success:
            raise RuntimeError(sol.message)
        h = sol.x[: len(h)]
        e = r + F @ h[:-1].astype("f") + A[:, 27] * h[-1]
        out = np.flatnonzero(tol - abs(e) < marg - eps)
        if np.isin(out, I).all():
            break
        I = np.union1d(I, out[np.argsort((tol - abs(e))[out])[:300]])
    print(
        "L1",
        marg,
        "count",
        len(out),
        "cost",
        sol.fun,
        "min",
        np.min(tol - abs(e)),
        flush=True,
    )
    best = dict(h=h, e=e)
    for it in range(6):
        weights = 1 / (np.maximum(marg - (tol[I] - abs(e[I])), 0) + 0.01)
        target[len(h) :] = weights
        sol = linprog(target, G, p, bounds=bounds, method="highs")
        h = sol.x[: len(h)]
        e = r + F @ h[:-1].astype("f") + A[:, 27] * h[-1]
        out = np.flatnonzero(tol - abs(e) < marg - eps)
        if not np.isin(out, I).all():
            break
        print(
            "W",
            marg,
            "count",
            len(out),
            "cost",
            sol.fun,
            "min",
            np.min(tol - abs(e)),
            flush=True,
        )
        best = dict(h=h, e=e)
    return best


s = solve(0.02)
h = s["h"]

x = s["e"] - h[-1] * A[:, 27]
marg = 0.018
need0 = x + tol + h[-1] < marg
need1 = tol - x < marg
assert not (need0 & need1).any()
V = np.unpackbits(np.load("11529.npy"), axis=1, bitorder="little")[:, : len(A)]
words = np.zeros(len(A), dtype=np.uint64)
for i, row in enumerate(V):
    if i != 31:
        words |= row.astype(np.uint64) << i
p = words[(need0 & A[:, 27].astype(bool)) | (need1 & ~A[:, 27].astype(bool))]
n = words[(need0 & ~A[:, 27].astype(bool)) | (need1 & A[:, 27].astype(bool))]
print("pc", len(p), len(n), "collisions", len(set(p) & set(n)), flush=True)


def space(p):
    b = int(p[0])
    vv = [int(q) ^ b for q in p[1:]]
    basis = [1 << i for i in range(36) if i not in [18, 19, 20, 31]]
    for v in vv:
        acc = [q for q in basis if (q & v).bit_count() & 1]
        if not acc:
            continue
        pivot = acc[0]
        basis = [q if q not in acc else q ^ pivot for q in basis if q != pivot]
    return basis


def plane(p, o):
    b = int(p[0])
    a = space(p)
    sig = np.zeros(len(o), dtype=np.uint32)
    for i, q in enumerate(a):
        sig |= (np.bitwise_count((o ^ b) & q) & 1).astype(np.uint32) << i
    if sig.min() == 0:
        return None
    return [(v, 1 ^ ((v & b).bit_count() & 1)) for v in a]


def merge(seed):
    """Grow groups whose affine hulls exclude every other forced label."""
    pp = list(map(int, p))
    random.Random(seed).shuffle(pp)
    banned = set(n.tolist() + pp)
    blocks = []
    while pp:
        v = pp.pop()
        span = {0}
        pos = [v]
        for a in pp[:]:
            u = a ^ v
            if not any((u ^ v ^ e) in banned for e in span if e):
                span |= {u ^ e for e in span}
                pp.remove(a)
                pos.append(a)
            if len(pos) >= 17:
                break
        forms = plane(
            np.array(pos, dtype=np.uint64),
            np.r_[n, np.setdiff1d(p, np.array(pos, dtype=np.uint64))],
        )
        if not forms:
            print("failed")
            return

        blocks.append(
            shrink(forms, np.r_[n, np.setdiff1d(p, np.array(pos, dtype=np.uint64))])
        )
    return blocks


def shrink(forms, O):
    """Quotient by absent syndromes of Hamming weight at most four."""
    sig = np.zeros(len(O), np.uint32)
    for j, (v, inv) in enumerate(forms):
        sig |= ((np.bitwise_count(O & v) & 1) ^ (inv ^ 1)).astype(np.uint32) << j
    while True:
        if len(forms) < 26:
            occ = np.zeros(1 << len(forms), np.uint8)
            occ[sig] = 1
            found = next(
                (
                    q
                    for i in range(1, 5)
                    for q in combinations(range(len(forms)), i)
                    if not occ[sum(1 << b for b in q)]
                ),
                None,
            )
        else:
            found = next(
                ((j,) for j in range(len(forms)) if not np.any(sig == 1 << j)), None
            )
        if not found:
            break
        p = found[0]
        bot = (sig >> p) & 1
        for j in found[1:]:
            sig ^= bot << j
            forms[j] = (forms[j][0] ^ forms[p][0], forms[j][1] ^ forms[p][1] ^ 1)
        sig = (sig & ((1 << p) - 1)) | ((sig >> (p + 1)) << p)
        forms.pop(p)
    return forms


best = None
for seed in range(20) if args.seed is None else [args.seed]:
    blocks = merge(seed)
    if blocks is None:
        continue
    score = sum(4 * len(z) - 10 for z in blocks)
    if best is None or score < best[0]:
        best = score, seed, blocks
    if score <= 238:
        break
if not best:
    raise RuntimeError("No valid cover")
score, seed, blocks = best
print(
    "Cover order",
    seed,
    "before fusion",
    score,
    "codimensions",
    [len(b) for b in blocks],
)
pred = A[:, 27].copy()
for block in blocks:
    flag = np.ones(len(A), dtype=np.uint8)
    for v, inv in block:
        flag &= (np.bitwise_count(words & v) & 1) ^ inv
    pred ^= flag
assert not np.any((need0 & (pred == 1)) | (need1 & (pred == 0)))
m, h, I, e = lp(pred)
print("Margin in 10^-12 turns", m, "screen minimum", np.min(tol - abs(e)))
assert np.min(tol - abs(e)) > 0
args.output.write_text(json.dumps(dict(weights=h.tolist(), blocks=blocks)))
