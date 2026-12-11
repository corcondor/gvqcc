"""Closed arithmetic schedule, free adaptive final erasures. Python 3.12 and kickmix 1."""

import hashlib
import json
import sys
from pathlib import Path

import kickmix

src = Path(sys.argv[1]).read_bytes()
rows = str(kickmix.Circuit.from_file(sys.argv[1])).splitlines()
assert rows[11346] == "HMR q18 b518" and rows[11396] == "HMR q19 b519"
# 11 classes, independently timed manipulations; enumerate x=1..4096 plus larger witnesses.
xs = (
    list(range(1, 4097))
    + list(range(4097, 65537, 17))
    + list(range(65537, 3133453, 513))
)
U = (1 << len(xs)) - 1
q = [sum((x >> i & 1) << j for j, x in enumerate(xs)) for i in range(22)] + [0] * 14
bits = set()
stack = [1]
sn = {}
for n, row in enumerate(rows, 1):
    if n in (11347, 11355, 11386, 11397, 11406):
        sn[n] = q.copy()
    if n == 11406:
        break
    op, *a = row.split()
    run = stack[-1] and ("if" not in a or a[-1] in bits)
    if op == "PUSH_CONDITION":
        stack.append(run)
        continue
    if op == "POP_CONDITION":
        stack.pop()
        continue
    if not run:
        continue
    m = [int(w[1:]) for w in a if w.startswith("q")]
    if op == "X":
        q[m[0]] ^= U
    elif op == "CX":
        q[m[1]] ^= q[m[0]]
    elif op == "CCX":
        q[m[2]] ^= q[m[0]] & q[m[1]]
    elif op in ("SWAP", "CSWAP"):
        i, j = m[-2:]
        d = (q[i] ^ q[j]) & (U if op == "SWAP" else q[m[0]])
        q[i] ^= d
        q[j] ^= d
    elif op == "HMR":
        q[m[0]] = 0
        bits.discard(a[1])
    elif op == "BIT_INVERT":
        bits.symmetric_difference_update([a[0]])
    else:
        assert op in (
            "Z",
            "CZ",
            "NEG",
            "CCZ",
            "Z_POW",
            "APPEND_TO_REGISTER",
            "REGISTER",
        )
A = q[32] & q[21] & q[33]
B = q[32] & q[21] & (q[20] ^ q[28] ^ q[33])
d = sn[11347][18]
V = sn[11397][19]
J = q[18]
P = {}


def add(w):
    while w and w.bit_length() in P:
        w ^= P[w.bit_length()]
    if w:
        P[w.bit_length()] = w


def rank():
    pv = P.copy()
    r = [len(P)]
    for v in (B, A):
        add(v)
        r.append(len(P))
    P.clear()
    P.update(pv)
    return r


def cut(q):
    for i, x in enumerate(q + [U]):
        for y in (q + [U])[: i + 1]:
            add(x & y)


base = q.copy()
base[18] = 0
cut(base)
for v in [d ^ A, V ^ B, J]:
    add(v)
r0 = rank()
cut(q)
r1 = rank()
for n in [11355, 11386, 11397]:
    cut(sn[n])
r2 = rank()
assert all(b == a + 1 and c == b + 1 for a, b, c in [r0, r1])
assert r2[0] == r2[1] == r2[2] - 1
print(
    json.dumps(
        dict(
            sha256=hashlib.sha256(src).hexdigest(),
            witnesses=len(xs),
            columns=["quadratic span + granted signs", "add B", "add A"],
            base=r0,
            hold_J=r1,
            before_V_erasure=r2,
        ),
        indent=2,
    )
)
