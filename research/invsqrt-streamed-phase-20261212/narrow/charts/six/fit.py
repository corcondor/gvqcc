"""Select and refit Walsh terms on a union of three adjacent dyadic blocks."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

CHART = 65536
SCALE = 2**35
SIGNS = np.array([1 - 2 * (i.bit_count() & 1) for i in range(8 * CHART)], np.int8)
W = np.array([[1, 1, 1], [1, -1, 1], [1, 1, -1], [1, -1, -1]], float)
SLACK = (
    0.005,
    0.025,
    0.05,
    0.075,
    0.1,
    0.125,
    0.15,
    0.175,
    0.2,
    0.225,
    0.25,
    0.275,
    0.3,
    0.325,
    0.35,
    0.375,
    0.4,
    0.425,
    0.45,
)


def fwht(y):
    y = y.copy()
    m = 1
    while m < y.shape[-1]:
        z = y.reshape(-1, 2 * m)
        u, v = z[:, :m].copy(), z[:, m:].copy()
        z[:, :m] = u + v
        z[:, m:] = u - v
        m *= 2
    return y


def supports(target, k, policy):
    b = len(target) // 3
    f = fwht(target.reshape(3, b)) / b
    p, q, r = f
    if policy == "plain":
        # Same three-way decomposition as the previous 159-rotation oracle.
        weights = np.concatenate([(q + r) * 0.5, (p - q) * 0.5, (p - r) * 0.5])
        ix = np.argsort(-abs(weights), kind="stable")[:k]
        return ix, weights[ix]
    # Each lower mask has three chart amplitudes. Rank the gains from
    # fitting the mean, isolating one block, and resolving the other two.
    mean = f.mean(axis=0)
    isolate = np.abs(f - mean).argmax(axis=0)
    a = np.arange(b)
    lone = f[isolate, a]
    others = 0.5 * (f.sum(axis=0) - lone)
    gains = np.vstack(
        [
            (np.abs(mean) * np.sqrt(3)) ** 2,
            1.5 * (lone - mean) ** 2,
            0.5 * (f[(isolate + 1) % 3, a] - f[(isolate + 2) % 3, a]) ** 2,
        ]
    )
    indices = np.argsort(-gains.ravel(), kind="stable")[:k]
    counts = np.bincount(indices % b, minlength=b)
    terms = {}
    for i in np.flatnonzero(counts):
        if counts[i] == 1:
            terms[i] = mean[i]
        elif counts[i] == 2:
            m = (3, 1, 2)[isolate[i]]
            terms[i] = 0.5 * (lone[i] + others[i])
            terms[i + m * b] = 0.5 * (lone[i] - others[i]) * W[m, isolate[i]]
        else:
            terms[i] = 0.5 * (q[i] + r[i])
            terms[i + b] = 0.5 * (p[i] - q[i])
            terms[i + 2 * b] = 0.5 * (p[i] - r[i])
    return np.array(list(terms)), np.array(list(terms.values()))


def fit(first, count, k, policy, focus=False):
    assert (first, count) in [(0, 3), (3, 3), (0, 6)]
    b = count * CHART // 3
    target = SCALE / np.sqrt(np.arange(3 * b) + (1 << 21) + first * CHART)
    if first == 3:
        # j=3,4,5 map to labels 2,1,0 by toggling q16 and ignoring q18.
        target = target.reshape(3, b)[::-1].reshape(-1)
    tol = target / 2**24
    ix, v = supports(target, k, policy)

    def evaluate(theta):
        matrix = np.zeros((4, b))
        matrix.ravel()[ix] = theta
        return fwht(W.T @ matrix).ravel()

    base = target - evaluate(v)
    dx = np.zeros(k)
    winner = None
    best = math.inf
    schedule = list(SLACK)
    if focus:
        schedule = [
            0.035,
            0.075,
            0.105,
            0.125,
            0.145,
            0.16,
            0.175,
            0.19,
            0.205,
            0.22,
            0.235,
            0.25,
            0.265,
            0.28,
            0.295,
            0.31,
            0.33,
            0.35,
        ]
    for t, slack in enumerate(schedule):
        if t >= 28:
            break
        cuts = np.empty(0, dtype=int)
        for it in range(22 if focus else 18):
            diff = abs(evaluate(dx) - base) - tol
            cost = diff.max()
            if cost < best and cost < 0:
                best = cost
                winner = dx.copy()
            if cost <= -slack + 1e-5:
                break
            fresh = np.flatnonzero(diff > -slack + 1e-6)
            if len(fresh) > 1100:
                fresh = np.argpartition(diff, -1100)[-1100:]
            cuts = np.union1d(cuts, fresh)
            a = SIGNS[cuts[:, None] & ix[None, :]].astype(float)
            y = base[cuts]
            allowed = tol[cuts] - slack

            def obj(z, a=a, y=y, allowed=allowed):
                raw = a @ z - y
                d = raw - np.clip(raw, -allowed, allowed)
                return d @ d, 2 * (a.T @ d)

            ans = minimize(
                obj,
                dx,
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": 90 if focus else 100, "gtol": 1e-6, "ftol": 1e-14},
            )
            dx = ans.x
            if ans.fun > 1e-4 and (
                ans.nit < (90 if focus else 100) or (it >= 3 and ans.fun > 0.01)
            ):
                break
        if cost > -slack + 1e-5:
            if not focus and winner is not None and slack + best > 0.002:
                # Bisect around the last feasible slack, warm-starting at
                # the best previously observed full-domain fit.
                del schedule[t + 1 :]
                schedule.append(0.5 * (slack - best))
                dx = winner.copy()
            else:
                break
    if winner is None:
        return None
    ticks = np.rint((v + winner) * (2**62 / SCALE)).astype(np.int64)
    margin = np.min(tol - abs(evaluate(ticks * (SCALE / 2**62)) - target)) / SCALE
    if margin <= 0:
        return None
    score = 22 * k * (0.56 * math.log2(k / (math.pi * margin)) + 5.3) / 4
    if first == 3:
        ticks *= np.where(ix & CHART, -1, 1)
    return {
        "first": first,
        "count": count,
        "k": k,
        "policy": policy,
        "focus": focus,
        "approx_cost": score,
        "margin": margin,
        "signed_ticks_2m62": [[int(m), int(t)] for m, t in zip(ix, ticks)],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("first", type=int)
    p.add_argument("count", type=int)
    p.add_argument("policy", choices=["plain", "shared"])
    p.add_argument("k", type=int, nargs="+")
    p.add_argument("--out", type=Path, default=Path("work"))
    p.add_argument("--focus", action="store_true")
    opt = p.parse_args()
    opt.out.mkdir(exist_ok=True, parents=True)
    for k in opt.k:
        t = fit(opt.first, opt.count, k, opt.policy, opt.focus)
        name = f"{opt.first}_{opt.count}_{opt.policy}_{k}"
        print(
            name, (t["approx_cost"], t["margin"]) if t else "no fit found", flush=True
        )
        if t:
            (opt.out / (name + ".json")).write_text(json.dumps(t, indent=1) + "\n")
