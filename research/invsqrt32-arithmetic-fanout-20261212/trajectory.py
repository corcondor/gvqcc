"""Independent KMB v2 replay adapted from f56e3b31. Supports up to 4096 classical bits.
Original builder: Syed Asad Ali. See NOTICE and LICENSE.txt.
Research only; this is not KickMix or the official verifier.
"""

import struct
from pathlib import Path

import numpy as np


def parse(path):
    d = Path(path).read_bytes()
    h = struct.unpack_from("<16s4I9Q", d)
    assert h[0] == bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf") and h[1] == 2
    p = 104
    a = {}
    while p < len(d):
        k, n = struct.unpack_from("<QQ", d, p)
        p += 16
        a[k] = d[p : p + n]
        p += n
    assert p == len(d)
    it = {
        k: iter(struct.unpack("<" + "I" * (len(a[k]) // 4), a[k])) for k in range(2, 10)
    }
    angles = iter(
        int.from_bytes(a[10][i : i + 16], "little") for i in range(0, len(a[10]), 16)
    )
    ops = []
    for o in a[1]:
        ar = (o & 0x30) >> 4
        q = tuple(next(it[k]) for k in {0: [], 1: [7], 2: [5, 6], 3: [2, 3, 4]}[ar])
        b = next(it[8]) if o & 64 else None
        c = next(it[9]) if o & 128 else None
        w = next(angles) if o & 127 == 19 else None
        ops.append((o, q, b, c, w))
    return h, a, ops


def replay(ops, x, hook=lambda *a: None, seed=None):
    n = len(x)
    mask = (1 << n) - 1

    def pack(y):
        return int.from_bytes(np.packbits(y, bitorder="little").tobytes(), "little")

    def unpack(v):
        return np.unpackbits(
            np.frombuffer(v.to_bytes((n + 7) // 8, "little"), np.uint8),
            bitorder="little",
        )[:n]

    q = [pack((x >> i) & 1) if i < 22 else 0 for i in range(36)]
    b = [0] * 4096
    stack = [mask]
    sign = 0
    rot = []
    rng = np.random.default_rng(seed)
    paid = 0
    for i, (o, qs, bt, bc, w) in enumerate(ops):
        k = o & 127
        a = stack[-1]
        a = a & b[bc] if o & 128 else a
        hook(i, q, a)
        if k == 1:
            if o & 128:
                stack.append(a)
            else:
                stack.pop()
        elif k == 0:
            sign ^= a
        elif k == 16:
            sign ^= a & q[qs[0]]
        elif k == 17:
            q[qs[0]] ^= a
        elif k == 18:
            q[qs[0]] &= ~a
        elif k == 19:
            rot.append((i, w, a & q[qs[0]]))
        elif k == 32:
            sign ^= a & q[qs[0]] & q[qs[1]]
        elif k == 33:
            q[qs[1]] ^= a & q[qs[0]]
        elif k == 34:
            z = a & (q[qs[0]] ^ q[qs[1]])
            q[qs[0]] ^= z
            q[qs[1]] ^= z
        elif k == 48:
            sign ^= a & q[qs[0]] & q[qs[1]] & q[qs[2]]
            paid += a.bit_count()
        elif k == 49:
            q[qs[2]] ^= a & q[qs[0]] & q[qs[1]]
            paid += a.bit_count()
        elif k == 50:
            z = a & q[qs[0]] & (q[qs[1]] ^ q[qs[2]])
            q[qs[1]] ^= z
            q[qs[2]] ^= z
            paid += a.bit_count()
        elif k == 80:
            coin = (
                0
                if seed is None
                else (
                    pack(rng.integers(0, 2, n, dtype=np.uint8))
                    if n <= 131072
                    else (mask if rng.integers(0, 2) else 0)
                )
            )
            b[bt] = (b[bt] & ~a) | (coin & a)
            sign ^= coin & a & q[qs[0]]
            q[qs[0]] &= ~a
        elif k == 64:
            b[bt] &= ~a
        elif k == 65:
            b[bt] |= a
        elif k == 66:
            b[bt] ^= a
        else:
            raise ValueError(o)
    assert len(stack) == 1
    errors = 0
    for i, v in enumerate(q):
        errors |= v ^ (pack((x >> i) & 1) if i < 22 else 0)
    return rot, sign, errors.bit_count(), paid / n, unpack
