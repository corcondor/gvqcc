"""Full parent replay for the diagnostic LP. HMR coins are set to zero.
The LP rounds each term to 2^-64 turns. The fixed-sum test uses exact
128-bit modular sums and rounds once. Final scores use Kickmix.
"""

import math
import sys
from fractions import Fraction

import numpy as np
from emit import parent_lines

N = 3133452


def pack(v):
    return int.from_bytes(np.packbits(v, bitorder="little"), "little")


def unpack(p):
    return np.unpackbits(
        np.frombuffer(p.to_bytes((N + 7) // 8, "little"), np.uint8),
        bitorder="little",
        count=N,
    )


def replay(rows, events):
    ones = (1 << N) - 1
    x = np.arange(1, N + 1, dtype=np.uint32)
    q = [pack(x >> j & 1) for j in range(22)] + [0] * 14
    sign = 0
    rot = []
    snapshots = {}
    stack = [True]
    bits = set()
    for n, line in enumerate(rows, 1):
        op, *args = line.split()
        enable = stack[-1] and ("if" not in args or args[-1] in bits)
        if op == "PUSH_CONDITION":
            stack.append(enable)
            continue
        if op == "POP_CONDITION":
            stack.pop()
            continue
        if not enable or op in ("REGISTER", "APPEND_TO_REGISTER"):
            continue
        if op == "BIT_INVERT":
            bits.symmetric_difference_update([args[0]])
            continue
        if op == "HMR":
            bits.discard(args[1])
        idx = [int(a[1:]) for a in args if a.startswith("q")]
        if n in events:
            snapshots[n] = q.copy()
        if op == "Z_POW":
            wt = Fraction(args[1]) / 2
            wt = (wt + Fraction(1, 2)) % 1 - Fraction(1, 2)
            rot.append((n, wt, q[idx[0]], idx[0]))
        elif op == "NEG":
            sign ^= ones
        elif op == "X":
            q[idx[0]] ^= ones
        elif op == "CX":
            q[idx[1]] ^= q[idx[0]]
        elif op == "CCX":
            q[idx[2]] ^= q[idx[0]] & q[idx[1]]
        elif op in ("SWAP", "CSWAP"):
            a, b = idx[-2:]
            m = (q[a] ^ q[b]) & (ones if op == "SWAP" else q[idx[0]])
            q[a] ^= m
            q[b] ^= m
        elif op == "HMR":
            q[idx[0]] = 0
        elif op in ("Z", "CZ", "CCZ"):
            m = ones
            for i in idx:
                m &= q[i]
            sign ^= m
        else:
            raise ValueError(line)
    assert stack == [True] and q == [pack(x >> j & 1) for j in range(22)] + [0] * 14
    return rot, sign, snapshots


def build(parent):
    rows = parent_lines(parent)
    rot, sign, snaps = replay(rows, {11529})
    roots = [math.isqrt((1 << 130) // x) for x in range(1, N + 1)]
    goal = np.fromiter((((z + 1) // 2) % (1 << 64) for z in roots), np.uint64, count=N)
    tol = np.fromiter((z >> 25 for z in roots), np.int64, count=N)
    total = unpack(sign).astype(np.uint64) << 63
    high = total.copy()
    low = np.zeros(N, dtype=np.uint64)

    def add(weight, mask):
        # Exact high and low halves of the 128-bit phase in turns.
        word = weight * (1 << 128)
        assert word.denominator == 1
        w = int(word) % (1 << 128)
        increment = np.uint64(w % 2**64) * mask
        low[:] += increment
        high[:] += np.uint64(w >> 64) * mask + (low < increment)

    def rounded_error():
        return (high + (low >> 63) - goal).view(np.int64)

    pair = 0
    pred = []
    angles = []
    lines = []
    for n, wt, p, _ in rot:
        w = round(wt * (1 << 64))
        u = unpack(p)
        total += u.astype(np.uint64) * np.uint64(w % (1 << 64))
        if n in (10984, 11529):
            pair += wt
        else:
            add(wt, u.astype(np.uint64))
        if (wt * 8).denominator != 1:
            pred.append(u)
            angles.append(float(wt))
            lines.append(n)
    err = (total - goal).view(np.int64)
    assert len(lines) == 33 and lines[16] == 10984 and lines[27] == 11529
    assert np.all(abs(err) <= tol)
    off = rounded_error()
    add(pair, np.uint64(1))
    on = rounded_error()
    np.savez("fixed.npz", off=off, on=on, tol=tol, prior=pred[27])
    np.save(
        "11529.npy",
        np.array(
            [
                np.frombuffer(q.to_bytes((N + 7) // 8, "little"), np.uint8)
                for q in snaps[11529]
            ]
        ),
    )
    np.savez(
        "basis.npz",
        A=np.stack(pred, axis=1),
        w=np.array(angles),
        L=np.array(lines),
        err=err.astype(float) / 2**64 * 1e12,
        tol=tol.astype(float) / 2**64 * 1e12,
    )


if __name__ == "__main__":
    build(sys.argv[1])
