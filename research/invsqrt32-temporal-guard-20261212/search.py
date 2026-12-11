"""Re-search from the prior partition. LP values are in 10^-12 turns.
This solver is for proposing circuits only, see scan.py for integer validation.
Original builder Syed Asad Ali. Adapted from measured-parity's grow.py.
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from bridge import transform
from build import SHA
from cosets import shrink
from scan import N, flags
from scipy.optimize import linprog
from trajectory import parse, replay


def capture(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == SHA
    x = np.arange(1, N + 1, dtype=np.uint32)
    snap = []

    def hook(i, q, a):
        if i == 11505:
            snap.extend(q)

    rots, s, dirty, _, u = replay(parse(path)[2], x, hook)
    assert not dirty
    w = sum(u(v).astype(np.uint64) << j for j, v in enumerate(snap))
    roots = [math.isqrt((1 << 130) // j) for j in range(1, N + 1)]
    goal = np.array([((g + 1) >> 1) % 2**64 for g in roots], np.uint64)
    t = np.array([g >> 25 for g in roots], np.float64) / 2**64 * 1e12
    del roots
    total = u(s).astype(np.uint64) << 63
    pred = []
    angles = []
    from fractions import Fraction

    for i, theta, z in rots:
        val = Fraction((theta + (1 << 127)) % (1 << 128) - (1 << 127), 1 << 128)
        p = u(z)
        total += p.astype(np.uint64) * np.uint64(round(val * 2**64) % 2**64)
        if theta % (1 << 125):
            pred.append(p)
            angles.append(float(val))
    assert len(pred) == 33
    A = np.stack(pred, axis=1)
    r = (total - goal).view(np.int64).astype(float) / 2**64 * 1e12
    for i in (16, 27):
        r -= A[:, i] * angles[i] * 1.0e12
    k = [i for i in range(33) if i not in (16, 27)] + [27]
    B = np.ascontiguousarray(A[:, k], np.float32)
    assert np.array_equal(w >> 31 & 1, B[:, -1])
    return w, B, t, r


def lp(c, F, tol, base):
    I = np.union1d(np.arange(0, len(tol), 1205), np.argsort(tol - abs(base))[:500])
    for _ in range(60):
        mat = np.c_[F[I].astype(float), c[I]]
        C = np.c_[np.vstack([mat, -mat]), np.ones(len(I) * 2)]
        rhs = np.r_[tol[I] - base[I], tol[I] + base[I]]
        sol = linprog(
            -np.eye(1, C.shape[1], C.shape[1] - 1)[0],
            C,
            rhs,
            bounds=(-1e4, 1e4),
            method="highs",
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        h = sol.x[:-1]
        m = sol.x[-1]
        e = base + F @ h[:-1].astype(np.float32)
        e += c * h[-1]
        margins = tol - abs(e)
        if margins.min() > m - 1e-3:
            return m, h
        failed = np.flatnonzero(margins < m - 1e-3)
        if len(failed) > 500:
            failed = failed[np.argpartition(margins[failed], 500)[:500]]
        I = np.union1d(I, failed)
    raise RuntimeError("active set did not converge")


def run(path, save):
    seed = json.loads(Path(__file__).with_name("seed.json").read_text())
    w, B, t, r = capture(path)
    h = np.array(seed["source"]["h"])
    e = r + B @ h.astype("f")
    b = B[:, -1].astype(bool)
    on = t - abs(e) < 0.0682
    off = t - abs(e + h[-1] * (1.0 - 2.0 * b)) < 0.0682
    assert not np.any(on & off) and (on.sum(), off.sum()) == (74, 436622)
    g = np.array(seed["groups"])
    reports = {}
    for name, words in [("early", w), ("temporal", transform(w))]:
        p, n = words[on], words[off]
        blocks = [shrink(p[g == j], np.r_[n, p[g != j]]) for j in range(4)]
        f = flags(words, blocks)
        assert f[on].all() and not f[off].any()
        c = (b ^ f).astype(np.uint8)
        m, h = lp(c, B[:, :-1], t, r)
        reports[name] = dict(
            blocks=blocks, margin=m, weights=h.tolist(), flips=int(f.sum())
        )
        print(name, [len(row) for row in blocks], m, int(f.sum()), flush=True)
    Path(save).write_text(json.dumps(reports, indent=2) + "\n")


if __name__ == "__main__":
    run(*sys.argv[1:])
