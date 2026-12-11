"""Check a 28-input dual witness for fixed rotation controls.
Run python angle_bound.py parent.kmb [--lp] alongside trajectory.py.
Default uses exact integer arithmetic only for the bound. --lp also
replays every input, then re-solves a restricted maximization LP.
"""

import hashlib
import math
import sys
from pathlib import Path

import numpy as np
from trajectory import parse, replay

X = [
    1896098,
    1910287,
    1434149,
    632577,
    1456954,
    2770065,
    1270109,
    1604155,
    2690966,
    1572670,
    2587473,
    1599713,
    2851189,
    1734781,
    1875971,
    1518773,
    1232814,
    2242986,
    2308093,
    1274250,
    2588896,
    1268687,
    1422462,
    2934197,
    906128,
    3118445,
    1875547,
    2014946,
]
W = [
    526531,
    866415,
    893216,
    23716,
    123080,
    134757,
    313161,
    188865,
    411249,
    1611865,
    551933,
    1093498,
    360780,
    -1031006,
    -530411,
    -261740,
    -143091,
    -156305,
    -86342,
    -198712,
    -20805,
    -534912,
    -2077940,
    -620093,
    -23716,
    -826531,
    -185889,
    -401573,
]


def upper(ops):
    assert len(X) == len(W) and min(X) >= 1 and max(X) <= 3133452
    rots, _, dirty, _, u = replay(ops, np.array(X, np.uint32))
    cols = [a for i, t, a in rots if t % (1 << 125)]
    assert len(cols) == 33 and not dirty and sum(W) == 0
    for a in cols:
        assert sum(w for j, w in enumerate(W) if a >> j & 1) == 0
    # The weighted phase is a multiple of 2^61 ticks for any angles,
    # common offset and input-dependent multiples of 1/8 turn. For
    # margin m, target distance to that lattice is <= T - m*L + L/2
    # by the triangle inequality and at most half a tick of rounding.
    roots = [math.isqrt((1 << 130) // x) for x in X]
    s = sum(((g + 1) >> 1) * w for g, w in zip(roots, W))
    d = abs((s + (1 << 60)) % (1 << 61) - (1 << 60))
    T = sum((g >> 25) * abs(w) for g, w in zip(roots, W))
    L = sum(map(abs, W))
    bound = (2 * (T - d) + L) // (2 * L)
    print(dict(T=T, L=L, d=d, upper_ticks=bound))
    assert bound == 58803292
    return bound


def active(ops, bound):
    from scipy.optimize import linprog

    x = np.arange(1, 3133453, dtype=np.uint32)
    rots, sign, dirty, _, u = replay(ops, x)
    assert not dirty
    roots = [math.isqrt((1 << 130) // int(i)) for i in x]
    tol = np.array([g >> 25 for g in roots], np.int64)
    goal = np.array([((g + 1) >> 1) % 2**64 for g in roots], np.uint64)
    del roots
    hi = u(sign).astype(np.uint64) << 63
    lo = np.zeros(len(x), np.uint64)
    cols = []
    for i, theta, z in rots:
        p = u(z)
        act = p.astype(np.uint64)
        new = lo + act * np.uint64(theta % (1 << 64))
        hi += act * np.uint64(theta >> 64) + (new < lo)
        lo = new
        if theta % (1 << 125):
            cols.append(p)
    m = int((tol - abs((hi + (lo >> 63) - goal).view(np.int64))).min())
    print(dict(parent_ticks=m, max_saving=36 * 33 * 0.56 / 4 * math.log2(bound / m)))
    e = (hi - goal).view(np.int64).astype(float) + lo.astype(float) / 2**64
    I = np.argsort(tol - abs(e))[:500]
    A = np.stack([p[I] for p in cols], axis=1).astype(float)
    C = np.c_[np.vstack([A, -A]), np.ones(2 * len(I))]
    rhs = np.r_[tol[I] - e[I], tol[I] + e[I]] * (1e12 / 2**64)
    lp = linprog(-np.eye(1, 34, 33)[0], C, rhs, bounds=(None, None), method="highs")
    assert lp.success
    rows = np.flatnonzero(-lp.ineqlin.marginals > 1e-12)
    print(
        dict(
            lp_upper_picoturns=-lp.fun,
            dual_support=len(rows),
            same_support=set(x[I[rows % len(I)]]) == set(X),
        )
    )


if __name__ == "__main__":
    path = Path(sys.argv[1])
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"
    )
    ops = parse(path)[2]
    bound = upper(ops)
    if "--lp" in sys.argv:
        active(ops, bound)
