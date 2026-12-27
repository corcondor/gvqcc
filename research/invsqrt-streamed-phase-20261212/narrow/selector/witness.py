"""Find an odd parity relation on forced labels that annihilates degree <= 4.
The final proof only needs check.py and the resulting list of input integers.
"""

import sys
from itertools import combinations

import numpy as np
from screen import data


def pack(row):
    return int.from_bytes(np.packbits(row, bitorder="little"), "little")


base, merged, tol, _ = data()
s = np.unpackbits(np.load("11529.npy"), axis=1, bitorder="little", count=len(tol))
# Ignore near ties in this discovery screen. Restrict to a dense slice to
# shrink the search. No restriction is assumed in the final checker.
on = base > tol + 64
if "--variable" in sys.argv:
    # The anchor x=716 needs the replacement rotation to be active.
    # Even its least negative legal angle cannot serve the off rows below.
    off = base + int(tol[715] - base[715]) + 2 < -tol - 64
else:
    off = merged < -tol - 64
mask = on | off
for j in [20, 28, 33, 32, 21, 27, 34, 17, 16, 15, 14]:
    mask &= s[j] == (s[j, mask].sum() * 2 > mask.sum())
ids = np.flatnonzero(mask)
variables = [pack(u[ids]) for u in s if u[ids].min() != u[ids].max()]
pivots = {}


def add(row, bit):
    while row:
        j = row.bit_length() - 1
        if j not in pivots:
            pivots[j] = (row, bit)
            return
        old, rhs = pivots[j]
        row ^= old
        bit ^= rhs
    if bit:
        raise ValueError("No parity certificate for this slice")


add(pack(on[ids]), 1)
for deg in range(5):
    for terms in combinations(variables, deg):
        row = (1 << len(ids)) - 1
        for term in terms:
            row &= term
        add(row, 0)
z = 0
for i, (row, rhs) in sorted(pivots.items()):
    if ((row & z).bit_count() & 1) != rhs:
        z |= 1 << i
for j, i in enumerate(ids):
    if (z >> j) & 1:
        print(int(i) + 1)
