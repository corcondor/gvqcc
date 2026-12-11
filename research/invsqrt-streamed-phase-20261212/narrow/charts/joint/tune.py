"""Generate quantized fixed-chart Walsh coefficients by squared-hinge fitting."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

N = 3 * 65536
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
    f0, f1, f2 = target.reshape(3, -1)
    spec = np.concatenate(
        [fwht((f1 + f2) * 0.5), fwht((f0 - f1) * 0.5), fwht((f0 - f2) * 0.5)]
    ) / (N // 3)
    ix = np.argsort(-np.abs(spec), kind="stable")[:k]
    a = SIGN[R[:, None] & ix[None, :]].astype(float)
    residual = (target - a @ spec[ix]) * SCALE
    tol = target * 2**11
    from scipy.optimize import minimize

    # Squared violations of the prescribed absolute tolerance (minus
    # desired phase slack). Test all rows after each fit to an active set.
    delta = np.zeros(k)
    okay = None
    for wanted in [0.05, 0.08, 0.11, 0.14]:
        cuts = np.empty(0, dtype=int)
        for it in range(15):
            v = np.abs(a @ delta - residual) - tol + wanted
            if v.max() < 1e-5:
                okay = delta.copy()
                break
            fresh = np.flatnonzero(v > 1e-6)
            cuts = np.union1d(cuts, fresh)
            aa, rr, tt = a[cuts], residual[cuts], tol[cuts] - wanted

            def obj(d, aa=aa, rr=rr, tt=tt):
                z = aa @ d - rr
                hinge = z - np.clip(z, -tt, tt)
                return hinge @ hinge, 2 * (aa.T @ hinge)

            out = minimize(
                obj,
                delta,
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": 160, "gtol": 1e-7, "ftol": 1e-14},
            )
            delta = out.x
            if out.fun > 1e-4 and out.nit < 160:
                break
            if out.fun > 0.01 and it > 2:
                break
        if okay is None or v.max() > 1e-5:
            break
    if okay is None:
        return None
    ticks = np.rint((spec[ix] + okay / SCALE) * 2**62).astype(np.int64)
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
    p.add_argument("j", type=int, choices=(0,))
    p.add_argument("sizes", type=int, nargs="+")
    args = p.parse_args()
    assert args.j == 0
    for k in args.sizes:
        r = fit(args.j, k)
        if r is None:
            print(args.j, k, "infeasible", flush=True)
            continue
        print(args.j, k, r["approx_cost"], r["margin"], r["rounds"], flush=True)
        Path(f"fit_{args.j}_{k}.json").write_text(json.dumps(r, indent=1) + "\n")
