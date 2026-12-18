from scan import *
import numpy as np


def makeq(x):
    def v(j):
        return int.from_bytes(
            np.packbits(((x >> j) & 1).astype(np.uint8), bitorder="little").tobytes(),
            "little",
        )

    return [(1 << len(x)) - 1] + [v(i) for i in range(22)] + [0] * 14


def sim(x, stops=(), bits=set(), source=d):
    M, *q = makeq(x)
    q1 = q.copy()
    end = max(stops, default=len(source))
    for i, op, a, g in trace(source):
        if i in stops:
            yield i, q.copy()
        if i >= end:
            return
        if op not in ("CX", "CCX", "X", "SWAP", "CSWAP", "HMR"):
            continue
        if g != I and not sum(t <= bits for t in g) % 2:
            continue
        if op == "HMR":
            q[a[0]] = 0
        elif op == "X":
            q[a[0]] ^= M
        elif op == "CX":
            q[a[1]] ^= q[a[0]]
        elif op == "CCX":
            q[a[2]] ^= q[a[0]] & q[a[1]]
        elif op == "SWAP":
            j, k = a
            q[j], q[k] = q[k], q[j]
        else:
            l, j, k = a
            r = q[l] & (q[j] ^ q[k])
            q[j] ^= r
            q[k] ^= r


def kernel(z):
    b = {}
    for i, v in enumerate(z):
        a = 1 << i
        while v:
            k = v.bit_length()
            if k not in b:
                b[k] = v, a
                break
            w, t = b[k]
            v ^= w
            a ^= t
        if not v:
            yield a


def loc(m):
    return [i for i in range(m.bit_length()) if m >> i & 1]


def rnd(n=4096, s=0):
    return np.random.default_rng(s).integers(1, 3133453, n, dtype=np.uint32)
