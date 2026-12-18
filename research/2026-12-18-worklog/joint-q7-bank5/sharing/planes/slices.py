"""A common pure degree-seven form on four parallel slices. Run after check.sh."""

from pathlib import Path
import sys, subprocess
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "affine"))
from flags import eq, top, ker, piv

if not __debug__:
    raise RuntimeError("assertions required")
x, y = np.loadtxt("points.txt", dtype=int).T
U, ix, g = np.unique(x % 16384, return_index=True, return_inverse=True)
assert len(U) == 5867 and np.array_equal(y[ix[g]], y)
A, d, W = eq(U, 7)
T, b = top(A, W, y[ix])
par = np.array([i.bit_count() % 2 for i in range(16384)], int)
masklist = [m for m in range(1 << 14) if m.bit_count() == 7]


def test(k, i, j, p, q):
    z = (par[(x >> 14) & i] ^ par[(x % 16384) & p]) + 2 * (
        par[(x >> 14) & j] ^ par[(x % 16384) & q]
    )
    B = np.zeros(len(U), np.int32)
    np.bitwise_or.at(B, g, 1 << z)
    R = {}
    for s in range(4):
        for u in ker([A[t] for t in np.flatnonzero((B >> s & 1) == 0)], d):
            piv(R, u)
    rows = [u for u, w in R.values()]
    assert len(rows) <= 256

    def packed(v):
        t = sum(((v & r).bit_count() & 1) << idx for idx, r in enumerate(rows))
        return " ".join(str((t >> (idx * 64)) % 2**64) for idx in range(4))

    assert any((b & r).bit_count() & 1 for r in rows)
    data = (
        str(k)
        + " "
        + packed(b)
        + " "
        + " ".join(packed(T.get(m, 0)) for m in masklist)
        + "\n"
    )
    result = subprocess.run(
        ["./plane"], input=data, text=True, capture_output=True, check=True
    )
    n, status, *counts = map(int, result.stdout.split())
    assert n == k and status in (0, 1, 2)
    print(k, i, j, p, q, len(rows), status, *counts, flush=True)
    return status


cases = [(k, i, j) for k, i, j, _, __, out in np.loadtxt("earlier.log", int) if not out]
assert len(cases) == 56
print("id a b slope1 slope2 dual status counts_by_direction")
sol = {k: test(k, i, j, 0, 0) for k, i, j in cases}
print("constant eliminated", sum(s == 0 for s in sol.values()))

# Slopes are witness choices, not additional assumptions on all inputs.
slopes = {
    19: (0, 768),
    192: (32, 640),
    193: (400, 768),
    184: (0, 672),
    148: (8324, 672),
    39: (0, 672),
    10: (0, 768),
    16: (384, 768),
}
for k, i, j in cases:
    if k in slopes:
        p, q = slopes[k]
        if not test(k, i, j, p, q):
            sol[k] = 0
assert sum(v == 0 for v in sol.values()) == 21
print(
    "excluded",
    sum(v == 0 for v in sol.values()),
    "open",
    [int(k) for k, v in sol.items() if v],
)
