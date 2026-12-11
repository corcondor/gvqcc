"""Integer phase replay and constrained projection search for the 32-angle circuit."""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from bridge import transform
from build import SHA
from trajectory import parse, replay

N = 3133452


def getdata(parent, candidate):
    assert hashlib.sha256(Path(parent).read_bytes()).hexdigest() == SHA
    x = np.arange(1, N + 1, dtype=np.uint32)
    snap = []

    def hook(i, q, a):
        if i == 11505:
            snap.extend(q)

    old, sg, dirty, _, u = replay(parse(parent)[2], x, hook)
    assert not dirty
    w = sum(u(v).astype(np.uint64) << j for j, v in enumerate(snap))
    del old
    snap.clear()
    ops = parse(candidate)[2]
    # Find the single inserted angle, after the other 31. HMR outcomes are zero.
    idx = [
        i
        for i, (op, qs, bt, bc, angle) in enumerate(ops)
        if op == 19 and angle % (1 << 125)
    ]
    assert len(idx) == 32 and ops[idx[-1]][1] == (31,)
    rots, sign, bad, _, u = replay(ops, x)
    assert not bad
    roots = [math.isqrt((1 << 130) // int(i)) for i in x]
    tol = np.array([g >> 25 for g in roots], np.int64)
    goal = np.array([((g + 1) >> 1) % 2**64 for g in roots], np.uint64)
    del roots
    hi = u(sign).astype(np.uint64) << 63
    lo = np.zeros(N, np.uint64)
    for i, theta, a in rots:
        if i == idx[-1]:
            alpha = theta
            actual = u(a).astype(bool)
            continue
        act = u(a).astype(np.uint64)
        new = lo + act * np.uint64(theta % (1 << 64))
        hi += act * np.uint64(theta >> 64) + (new < lo)
        lo = new
    err0 = (hi + (lo >> 63) - goal).view(np.int64)
    new = lo + np.uint64(alpha % (1 << 64))
    err1 = (hi + np.uint64(alpha >> 64) + (new < lo) + (new >> 63) - goal).view(
        np.int64
    )
    return w, actual, tol, err0, err1


def flags(w, groups):
    z = np.zeros(len(w), bool)
    for block in groups:
        f = np.ones(len(w), bool)
        for v, b in block:
            f &= ((np.bitwise_count(w & v) & 1) ^ b).astype(bool)
        z ^= f
    return z


def evaluate(parent, candidate, plan):
    from build import factor

    cfg = json.loads(Path(plan).read_text())
    w, actual, tol, e0, e1 = getdata(parent, candidate)
    late = transform(w)
    b = (w >> 31 & 1).astype(bool)
    f = flags(late, cfg["blocks"])
    eq = ((late >> 25 ^ late >> 31) & 1) == 0
    assert not np.any(f & ~eq)
    base = b ^ f
    domain = eq & ((late >> 33 & 1) != 0)
    first = min(map(factor, cfg["blocks"]), key=len)
    ds = []
    for d in range(1, 32):
        delta = sum(1 << j for i, j in enumerate([2, 6, 10, 14, 35]) if d >> i & 1)
        if all((delta & v).bit_count() % 2 == 0 for v, _ in first):
            ds.append(d)

    def measurement(c, t, u, v):
        err = np.where(c, v, u)
        m = t - abs(err)
        frac = abs(err) / t
        return dict(
            violations=int((m < 0).sum()),
            min_ticks=int(m.min()),
            min_turns=float(m.min() / 2**64),
            worst_ratio=float(frac.max()),
            mean_squared_ratio=float(np.mean(frac**2)),
        )

    def metrics(c):
        err = np.where(c, e1, e0)
        return dict(
            **measurement(c, tol, e0, e1),
            min_x=int((tol - abs(err)).argmin()) + 1,
            worst_x=int((abs(err) / tol).argmax()) + 1,
            changed_vs_parent_bit=int((b ^ c).sum()),
        )

    tw, u, v, ts, small = [z[domain] for z in [late, e0, e1, tol, base]]
    candidates = []
    for d in ds:
        for ell in range(1, 32):
            if (d & ell).bit_count() % 2 == 0:
                continue
            mask = sum(1 << j for i, j in enumerate([4, 8, 12, 23, 22]) if ell >> i & 1)
            change = (np.bitwise_count(tw & mask) & 1).astype(bool)
            for inv in [0, 1]:
                dx = change ^ bool(inv)
                stats = measurement(small ^ dx, ts, u, v)
                candidates.append(
                    dict(
                        direction=d,
                        linear=ell,
                        constant=inv,
                        changed=int(dx.sum()),
                        **stats,
                    )
                )
    winner = max(candidates, key=lambda a: a["min_ticks"])
    assert all(winner[k] == v for k, v in cfg["sharing"].items())
    assert np.array_equal(actual[~domain], base[~domain])
    X = (late >> 4 ^ late >> 23 ^ late >> 22) & 1
    assert np.array_equal(actual, base ^ (domain & X.astype(bool)))
    checks = {
        key: metrics(z) for key, z in [("before_product", base), ("shared", actual)]
    }
    assert not checks["shared"]["violations"]
    print(
        json.dumps(
            dict(
                sha256=hashlib.sha256(Path(candidate).read_bytes()).hexdigest(),
                scope="integer replay for all x on zero HMR branch",
                inputs=N,
                checks=checks,
                affected_domain=int(domain.sum()),
                kernel_nonzero=ds,
                before_on_domain=measurement(small, ts, u, v),
                chosen=winner,
                feasible=sum(not c["violations"] for c in candidates),
                search=candidates,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    evaluate(*sys.argv[1:])
