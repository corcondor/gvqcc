"""Authenticate an impossibility witness from just the original KMB.
Optionally regenerate the witness from #685's 3,908 x values.
"""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from build import SHA
from trajectory import parse, replay


def traces(path, xs):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == SHA
    ops = parse(path)[2]
    assert len(set(xs)) == len(xs) and min(xs) >= 1 and max(xs) <= 3133452
    x = np.array(xs + [716], np.uint32)
    mask = (1 << len(xs)) - 1
    cols = {mask: None}

    def capture(i, q, a):
        for w in q:
            cols.setdefault(w & mask, None)

    rots, sign, dirty, _, u = replay(ops, x, capture)
    assert not dirty  # also covers the last boundary, equal to the first
    roots = [math.isqrt((1 << 130) // int(i)) for i in x]
    tol = np.array([g >> 25 for g in roots], np.int64)
    goal = np.array([((g + 1) >> 1) % 2**64 for g in roots], np.uint64)
    high = u(sign).astype(np.uint64) << 63
    low = np.zeros(len(x), np.uint64)
    lost = []
    for i, w, a in rots:
        if i in {10960, 11505}:
            lost.append(i)
            continue
        inc = u(a).astype(np.uint64)
        new = low + inc * np.uint64(w % (1 << 64))
        high += inc * np.uint64(w >> 64) + (new < low)
        low = new
    assert lost == [10960, 11505]
    e = (high + (low >> 63) - goal).view(np.int64)
    assert np.all((e > -(1 << 62)) & (e < 1 << 62))
    assert e[-1] > tol[-1]
    hi = int(tol[-1]) - int(e[-1]) + 1
    lo = -int(tol[-1]) - int(e[-1]) - 1
    assert -(1 << 62) < lo <= hi < 0
    on = abs(e) > tol
    off = e + hi + 1 < -tol
    assert np.all(on ^ off)
    y = int.from_bytes(np.packbits(on[:-1], bitorder="little"), "little")
    return cols, y, len(ops) + 1


def derive(path, original_ids):
    xs = list(map(int, Path(original_ids).read_text().split()))
    cols, y, _ = traces(path, xs)
    piv = {}

    def reduce(w):
        while w and (k := w.bit_length() - 1) in piv:
            w ^= piv[k]
        return w

    for w in cols:
        v = reduce(w)
        if v:
            piv[v.bit_length() - 1] = v
    r = reduce(y)
    assert r
    z = 1 << (r.bit_length() - 1)
    for k, v in sorted(piv.items()):
        if (v & z).bit_count() % 2:
            z |= 1 << k
    assert (z & y).bit_count() % 2 == 1 and all(
        (v & z).bit_count() % 2 == 0 for v in cols
    )
    return sorted(x for i, x in enumerate(xs) if z >> i & 1)


if __name__ == "__main__":
    xs = json.loads(Path(__file__).with_name("witness.json").read_text())
    if len(sys.argv) == 3:
        assert derive(sys.argv[1], sys.argv[2]) == xs
    cols, y, n = traces(sys.argv[1], xs)
    assert y.bit_count() % 2 and all(w.bit_count() % 2 == 0 for w in cols)
    print(
        json.dumps(
            dict(
                parent_sha=SHA,
                anchor_x=716,
                inputs=len(xs),
                required_ones=y.bit_count(),
                required_zeros=len(xs) - y.bit_count(),
                boundaries=n,
                tested_wire_positions=36 * n,
                wire_parity=0,
                target_parity=1,
                all_HMR=0,
            ),
            indent=2,
        )
    )
