"""Regenerate or verify a dual witness for products with one factor in the phase window."""

import hashlib
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from and_obstruction import independent, pack
from build import SHA
from trajectory import parse, replay


def make(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    ops = parse(path)[2]
    xs = np.arange(46 << 16, 47 << 16, dtype=np.uint32)
    xs = np.r_[xs, np.uint32(716)]
    roots = [math.isqrt((1 << 130) // int(i)) for i in xs]
    tol = np.array([r >> 25 for r in roots], np.int64)
    goal = np.array([((r + 1) >> 1) % (1 << 64) for r in roots], np.uint64)
    # Include all wires at all boundaries. The final boundary repeats the input.
    v = {}
    u = {}

    def visit(i, q, a):
        for f in q:
            v.setdefault(f, None)
        if 10577 <= i <= 11687:
            for f in q:
                u.setdefault(f, None)

    rots, sign, bad, _, unpack = replay(ops, xs, visit)
    assert bad == 0
    high = unpack(sign).astype(np.uint64) << 63
    low = np.zeros(len(xs), np.uint64)
    for i, w, b in rots:
        if i in (10960, 11505):
            continue
        act = unpack(b).astype(np.uint64)
        nxt = low + act * np.uint64(w % (1 << 64))
        high += act * np.uint64(w >> 64) + (nxt < low)
        low = nxt
    e = (high + (low >> 63) - goal).view(np.int64)
    assert np.all((e > -(1 << 62)) & (e < 1 << 62))
    assert e[-1] > tol[-1]
    hi = int(tol[-1]) - int(e[-1]) + 1
    lo = -int(tol[-1]) - int(e[-1]) - 1
    assert -(1 << 62) < lo <= hi < 0
    on = abs(e) > tol
    off = e + hi + 1 < -tol
    care = on | off
    care[-1] = False
    assert not np.any(on & off)
    mask = pack(care)
    y = pack(on) & mask
    V = independent([mask] + [f & mask for f in v])
    U = independent([mask] + [f & mask for f in u])
    print(
        "rank",
        len(V),
        len(U),
        len(V) * len(U),
        mask.bit_count(),
        y.bit_count(),
        flush=True,
    )
    return U, V, y, mask


def verify(path, tool=None):
    U, V, y, mask = make(path)
    if tool:
        # Positions 0..65535 correspond to x=46*65536..47*65536-1.
        dat = bytearray(f"{len(U) * len(V)} 1024\n".encode())
        for u in U:
            for v in V:
                dat.extend((u & v).to_bytes(8192, "little"))
        dat.extend(y.to_bytes(8192, "little"))
        z = subprocess.run([tool], input=dat, check=True, stdout=subprocess.PIPE)
        witness = int.from_bytes(z.stdout, "little")
    else:
        witness = int.from_bytes(
            Path(__file__).with_name("product_witness.bin").read_bytes(), "little"
        )
    assert not witness & ~mask and (y & witness).bit_count() % 2 == 1
    # Independent verification does not use the large matrix or C++.
    assert all(((witness & u) & v).bit_count() % 2 == 0 for u in U for v in V)
    print("verified", witness.bit_count(), "rows,", (witness & y).bit_count(), "on.")
    if tool:
        Path("new_witness.bin").write_bytes(witness.to_bytes(8192, "little"))


if __name__ == "__main__":
    verify(Path(sys.argv[1]), *sys.argv[2:])
