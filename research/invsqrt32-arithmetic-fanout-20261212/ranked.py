"""Search a new partition derived from the previous temporal plan.
Usage: python ranked.py parent.kmb path/to/temporal-directory ./ranked seed.json result.json [success number]
Requires ranked.cpp compiled with libstdc++ as used for the archived plan.
"""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(sys.argv[2]).resolve()))
from bridge import transform
from scan import flags
from search import capture, lp


def solve(x, y):
    y = y[((y >> 25 ^ y >> 31) & 1) == 0]
    eq = 1 << 25 | 1 << 31
    olist = [j for j in range(36) if j not in (18, 19, 20, 25, 28, 32, 33)]
    b = int(x[0])
    av = [1 << j for j in olist]
    for w in x[1:] ^ b:
        bad = [j for j in av if int(j & w).bit_count() % 2]
        if bad:
            av = [j if j not in bad else j ^ bad[0] for j in av if j != bad[0]]
    ts = sum(
        (np.bitwise_count((y ^ b) & v) & 1).astype(np.int32) << j
        for j, v in enumerate(av)
    )
    cls = (y >> 28 & 1) | (y >> 31 & 6)
    k = len(av)
    N = 1 << k
    occ = np.zeros((8, N), np.uint8)
    occ[cls, ts] = 1
    if occ[0, 0]:
        return
    zz = np.arange(N)
    empty = zz[occ[0] == 0]
    best = []

    def dfs(space, dirs, opts):
        nonlocal best
        if len(dirs) > len(best):
            best = dirs
        for i, off in enumerate(opts):
            if len(best) >= k - 8:
                break
            new = space ^ off
            more = opts[i + 1 :]
            higher = more[more >= (1 << int(off).bit_length())]
            higher = higher[((higher >> int(off).bit_length() - 1) & 1) == 0]
            if len(higher):
                for u in new:
                    higher = higher[occ[0, higher ^ u] == 0]
                    if not len(higher):
                        break
            dfs(np.r_[space, new], dirs + [int(off)], higher)

    dfs(np.array([0]), [], empty[1:])
    for l in range(len(best), -1, -1):
        d = best[:l]
        forms = av.copy()
        values = zz.copy()
        for off in reversed(d):
            bit = off.bit_length() - 1
            for j in range(bit):
                if off >> j & 1:
                    forms[j] ^= forms[bit]
            forms.pop(bit)
            values ^= (values >> bit & 1) * off
            values = (values & ((1 << bit) - 1)) | ((values >> (bit + 1)) << bit)
        occ2 = np.zeros((8, 1 << len(forms)), np.uint8)
        occ2[cls, values[ts]] = 1
        for shift in np.flatnonzero(occ2[2] == 0):
            if any(
                occ2[bit, (int(shift) if bit & 2 else 0)] for bit in [1, 3, 4, 5, 6, 7]
            ):
                continue
            r = [
                (u | ((int(shift) >> j & 1) << 32), 1 ^ ((u & b).bit_count() & 1))
                for j, u in enumerate(forms)
            ]
            return r + [(eq, 1)]
    return None


def run(parent, executable, source, output, target="112"):
    q = json.loads(Path(source).read_text())
    W, B, t, r = capture(parent)
    h = np.array(q["source"]["h"])
    e = r + B @ h.astype("f")
    b = B[:, -1].astype(bool)
    on = t - abs(e) < 0.0682
    off = t - abs(e + h[-1] * (1.0 - 2.0 * b)) < 0.0682
    assert not np.any(on & off) and (on.sum(), off.sum()) == (74, 436622)
    w = transform(W)
    p, n = w[on], w[off]
    hard = n[
        ((n & (1 << 28 | 1 << 32 | 1 << 33)) == 0) & (((n >> 25 ^ n >> 31) & 1) == 0)
    ]
    assert all(
        (((p >> 25 ^ p >> 31) & 1) == 0) & ((p & (1 << 28 | 1 << 32 | 1 << 33)) == 0)
    )
    data = " ".join(str(int(v)) for v in np.r_[p, hard])
    groups = subprocess.check_output([executable, target], input=data, text=True)
    g = np.fromstring(groups, dtype=int, sep=" ")
    assert len(g) == 74
    blocks = [solve(p[g == j], np.r_[n, p[g != j]]) for j in range(4)]
    f = flags(w, blocks)
    assert np.all(f[on]) and not np.any(f[off])
    c = (b ^ f).astype(np.uint8)
    m, z = lp(c, B[:, :-1], t, r)
    print("block lengths", list(map(len, blocks)), "margin", m, "flips", int(f.sum()))
    result = dict(
        blocks=blocks,
        source=q["source"],
        groups=g.tolist(),
        forced=int(on.sum()),
        banned=int(off.sum()),
        grow_seed=44,
        weights=z.tolist(),
        margin=m,
        flips=int(f.sum()),
    )
    Path(output).write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    run(sys.argv[1], *sys.argv[3:])
