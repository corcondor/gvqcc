"""Check the generic-angle degree certificate from its 3,910 recorded rows.

This is independent of Kickmix and of the LP. It certifies the implication
from the recorded cut states and base errors. To authenticate the rows
against the pinned circuit as well, run reproduce.sh with the parent.
"""

import gzip
from itertools import combinations
from math import isqrt
from pathlib import Path
from struct import iter_unpack
import sys

folder = Path(__file__).resolve().parent
raw = gzip.decompress((folder / "variable.bin.gz").read_bytes())
if len(sys.argv) > 1:
    assert gzip.decompress(Path(sys.argv[1]).read_bytes()) == raw
rows = list(iter_unpack("<IQq", raw))
ids = list(map(int, (folder / "variable.txt").read_text().split()))
assert len(rows) == 3910 and [x for x, _, _ in rows] == ids + [716, 1274250]
assert len(set(ids)) == 3908


def tol(x):
    assert 1 <= x <= 3133452
    return isqrt((1 << 130) // x) >> 25


a, b = rows[-2:]
assert a[2] > tol(a[0])
lo = -tol(a[0]) - a[2] - 1
hi = tol(a[0]) - a[2] + 1
assert -(2**62) < lo <= hi < 0
assert b[2] + hi + 1 < -tol(b[0]) and abs(b[2]) <= tol(b[0])
limit = tol(b[0]) - abs(b[2])
assert limit == 58803292
signals = [0] * 36
y = 0
for j, (x, q, e) in enumerate(rows[:-2]):
    assert q < 1 << 36 and abs(e) < 1 << 62
    t = tol(x)
    must_on = abs(e) > t
    must_off = e + hi + 1 < -t
    assert must_on != must_off
    y += int(must_on)
    for i in range(36):
        signals[i] |= ((q >> i) & 1) << j
assert y % 2 == 1
n = 0
for degree in range(5):
    for cols in combinations(signals, degree):
        mask = (1 << len(ids)) - 1
        for col in cols:
            mask &= col
        assert mask.bit_count() % 2 == 0
        n += 1
assert n == 66712
print(
    f"PASS: {len(ids)} witnesses, {y} forced on, {n} monomials, margin <= {limit} ticks"
)
