import json
import sys
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path

import kickmix as km
import numpy as np

N = 3133452
x = np.arange(1, N + 1, dtype=np.uint32)


def packed(b):
    return np.packbits(b, bitorder="little")


q = [packed((x >> j) & 1) for j in range(34)]
valid = packed(x > 0)
path = Path(sys.argv[1])
c = km.Circuit.from_file(str(path))
angles = []
mask = []
hashes = {}
total = np.zeros(N, dtype=np.uint64)
M = (1 << 64) - 1


def wire(t):
    return int(t[1:])


for i, line in enumerate(str(c).splitlines()):
    g, *a = line.split()
    if g == "X":
        q[wire(a[0])] ^= valid
    if g == "CX":
        q[wire(a[1])] ^= q[wire(a[0])]
    if g == "CCX":
        r, s, t = map(wire, a)
        q[t] ^= q[r] & q[s]
    if g == "CSWAP":
        r, s, t = map(wire, a)
        tmp = q[r] & (q[s] ^ q[t])
        q[s] ^= tmp
        q[t] ^= tmp
    if g == "HMR":
        q[wire(a[0])].fill(0)
    if g == "Z_POW":
        b = q[wire(a[0])].copy()
        h = sha256(b).hexdigest()
        if not b.any():
            print("empty", len(angles), line)
        if h in hashes:
            print("duplicate", len(angles), hashes[h])
        hashes[h] = len(angles)
        wt = Fraction(a[1]) * (1 << 63)
        assert wt.denominator == 1
        angles.append(int(wt))
        mask.append(b)
        np.add(
            total,
            np.uint64(int(wt) & M),
            out=total,
            where=np.unpackbits(b, count=N, bitorder="little").view(bool),
        )
P = np.array(mask)
np.save("P.npy", P)
Path("angles.json").write_text(json.dumps(angles))
print("Npred", len(angles), "unique", len(hashes), flush=True)
rs = [isqrt((1 << 130) // i) for i in range(1, N + 1)]
tol = np.fromiter((r >> 25 for r in rs), dtype=np.int64)
err = (total - np.fromiter((((r + 1) >> 1) & M for r in rs), dtype=np.uint64)).view(
    np.int64
)
print("worst margin", min(tol - abs(err)), flush=True)
np.save("tol.npy", tol)
np.save("err.npy", err)
