"""Generate quantized fixed-chart Walsh coefficients by an active-set LP."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

N = 65536
R = np.arange(N)
SIGN = np.array([1 - 2 * (k.bit_count() & 1) for k in range(N)], dtype=np.int8)
SCALE = 2**35


def fwht(a):
    y = a.copy()
    m = 1
    while m < len(y):
        z = y.reshape(-1, 2 * m)
        u, v = z[:, :m].copy(), z[:, m:].copy()
        z[:, :m] = u + v
        z[:, m:] = u - v
        m *= 2
    return y


def fit(j, k):
    x = (1 << 21) + j * N + R
    target = 1 / np.sqrt(x)
    spec = fwht(target) / N
    ix = np.argsort(-np.abs(spec), kind="stable")[:k]
    a = SIGN[R[:, None] & ix[None, :]].astype(float)
    residual = (target - a @ spec[ix]) * SCALE
    tol = target * 2**11

    # Each cut is one polarity (+ or -) of the phase bound at a chart input.
    # Minimize max(|phase error|-tolerance), directly optimizing the slack.
    def separate(delta):
        diff = a @ delta - residual
        cost = abs(diff) - tol
        idx = np.argpartition(cost, -160)[-160:]
        return idx + (diff[idx] < 0).astype(int) * N, float(cost.max())

    cuts, _ = separate(np.zeros(k))
    cuts = np.r_[cuts, np.random.default_rng(17).integers(0, 2 * N, 240)]
    obj = np.r_[np.zeros(k), 1.0]
    for it in range(64):
        rows = cuts % N
        s = 1.0 - 2 * (cuts // N)
        lhs = np.column_stack([a[rows] * s[:, None], -np.ones(len(cuts))])
        rhs = tol[rows] + s * residual[rows]
        opt = linprog(obj, A_ub=lhs, b_ub=rhs, bounds=(None, None), method="highs")
        if not opt.success:
            raise RuntimeError(opt.message)
        add, peak = separate(opt.x[:-1])
        if opt.fun > 0:
            return None
        if peak <= opt.fun + 1e-6:
            break
        keep = cuts[np.argpartition(opt.slack, min(340, len(cuts) - 1))[:340]]
        cuts = np.union1d(keep, add)
    if peak >= 0:
        return None
    ticks = np.rint((spec[ix] + opt.x[:-1] / SCALE) * 2**62).astype(np.int64)
    err = abs(a @ ticks.astype(float) / 2**62 - target)
    margin = float(np.min(target / 2**24 - err))
    if margin <= 0:
        return None
    score = 22 * k * (0.56 * math.log2(k / (math.pi * margin)) + 5.3) / 4
    return {
        "j": j,
        "k": k,
        "approx_cost": score,
        "margin": margin,
        "rounds": it + 1,
        "signed_ticks_2m62": [[int(m), int(t)] for m, t in zip(ix, ticks)],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("j", type=int, choices=(0, 1, 2))
    p.add_argument("sizes", type=int, nargs="+")
    args = p.parse_args()
    for k in args.sizes:
        r = fit(args.j, k)
        if r is None:
            print(args.j, k, "infeasible", flush=True)
            continue
        print(args.j, k, r["approx_cost"], r["margin"], r["rounds"], flush=True)
        Path(f"fit_{args.j}_{k}.json").write_text(json.dumps(r, indent=1) + "\n")
