"""Exact final-angle replay & selector schedule search. No reliance on LP precision.
For each of five independent lanes we may stop before its swap, or after
its swap and any subset of its two controlled updates. The first lane
also allows stopping before or after its swap. No postulated time shortcut.
"""

import hashlib
import json
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np
from bridge import transform
from build import SHA
from trajectory import parse, replay

N = 3133452


def getdata(parent, candidate):
    assert hashlib.sha256(Path(parent).read_bytes()).hexdigest() == SHA
    x = np.arange(1, N + 1, dtype=np.uint32)
    snap = []

    def hook(i, q, a):
        if i == 11505:
            snap.extend(q)

    old, sg, dirty, _, u = replay(parse(parent)[2], x, hook)
    assert not dirty
    w = sum(u(v).astype(np.uint64) << j for j, v in enumerate(snap))
    del old
    snap.clear()
    ops = parse(candidate)[2]
    # Find the single inserted angle, after the other 31. HMR outcomes are zero.
    idx = [
        i
        for i, (op, qs, bt, bc, angle) in enumerate(ops)
        if op == 19 and angle % (1 << 125)
    ]
    assert len(idx) == 32 and ops[idx[-1]][1] == (31,)
    rots, sign, bad, _, u = replay(ops, x)
    assert not bad
    roots = [math.isqrt((1 << 130) // int(i)) for i in x]
    tol = np.array([g >> 25 for g in roots], np.int64)
    goal = np.array([((g + 1) >> 1) % 2**64 for g in roots], np.uint64)
    del roots
    hi = u(sign).astype(np.uint64) << 63
    lo = np.zeros(N, np.uint64)
    for i, theta, a in rots:
        if i == idx[-1]:
            alpha = theta
            actual = u(a).astype(bool)
            continue
        act = u(a).astype(np.uint64)
        new = lo + act * np.uint64(theta % (1 << 64))
        hi += act * np.uint64(theta >> 64) + (new < lo)
        lo = new
    err0 = (hi + (lo >> 63) - goal).view(np.int64)
    new = lo + np.uint64(alpha % (1 << 64))
    err1 = (hi + np.uint64(alpha >> 64) + (new < lo) + (new >> 63) - goal).view(
        np.int64
    )
    return w, actual, tol, err0, err1


def flags(w, groups):
    z = np.zeros(len(w), bool)
    for block in groups:
        f = np.ones(len(w), bool)
        for v, b in block:
            f &= ((np.bitwise_count(w & v) & 1) ^ b).astype(bool)
        z ^= f
    return z


def schedules(w, p0, p1, groups):
    # Count only true violations with final angles. For each x, p0 and p1
    # mean that selecting 0 and 1 respectively fails the threshold.
    before = (w >> 31 & 1).astype(bool)
    banned = np.where(before, p0, p1)
    required = np.where(before, p1, p0)
    variable = ((w >> 32) & 3) != 0
    static = (~variable) & (banned | required)
    assert np.array_equal(flags(w[static], groups), required[static])
    care = variable & (banned | required)
    w = w[care]

    def pack(a):
        return int.from_bytes(np.packbits(a, bitorder="little"), "little")

    wanted = pack(required[care])
    ones = (1 << len(w)) - 1
    bits = [pack(w >> j & 1) for j in range(36)]
    bits[31] ^= ones
    s, t = bits[32:34]
    lanes = [
        (25, 31, 0, 1),
        (2, 3, 4, 5),
        (6, 7, 8, 9),
        (10, 11, 12, 13),
        (14, 26, 23, 30),
        (35, 34, 22, 27),
    ]
    opts = []
    for j, (a, b, c, d) in enumerate(lanes):
        u, v = bits[a], bits[b]
        z = (u ^ v) & s
        lane = [(0, u, v)]
        for mode in range(1 if j == 0 else 4):
            lane.append(
                (
                    1 + mode.bit_count(),
                    u ^ z ^ ((t & bits[c]) if mode & 1 else 0),
                    v ^ z ^ (((s ^ t) & bits[d]) if mode & 2 else 0),
                )
            )
        opts.append(lane)

    def affine(q, m, b):
        a = ones if b else 0
        while m:
            k = m & -m
            a ^= q[k.bit_length() - 1]
            m ^= k
        return a

    records = []
    for schedule in product(*map(lambda a: range(len(a)), opts)):
        q = bits.copy()
        cost = 0
        for j, (a, b, c, d) in enumerate(lanes):
            n, q[a], q[b] = opts[j][schedule[j]]
            cost += n
        q[31] ^= ones
        val = 0
        for block in groups:
            h = ones
            for m, b in block:
                h &= affine(q, m, b)
                if not h:
                    break
            val ^= h
        fail = (val ^ wanted).bit_count()
        no_mem = (val ^ wanted ^ q[31] ^ bits[31] ^ ones).bit_count()
        records.append((cost, fail, no_mem, schedule))
    assert len(records) == 6250
    count = [sum(r[i] == 0 for r in records) for i in [1, 2]]
    best = min((r for r in records if not r[1]), key=lambda v: v[0])
    return dict(
        schedules=len(records),
        varying_rows=len(w),
        constant_care_rows=int(static.sum()),
        passing_with_old_bit=count[0],
        passing_with_current_bit=count[1],
        shortest_with_old_bit=best,
        best_current_only=min(r[2] for r in records),
        full_late=records[-1],
        full_early=records[0],
        by_crossed_gates=[
            dict(
                gates=j,
                n=len(rr),
                keep=sum(r[1] == 0 for r in rr),
                current=sum(r[2] == 0 for r in rr),
                min_keep=min(r[1] for r in rr),
                min_current=min(r[2] for r in rr),
            )
            for j in range(17)
            if (rr := [r for r in records if r[0] == j])
        ],
    )


def evaluate(parent, candidate, fn):
    w, actual, tol, e0, e1 = getdata(parent, candidate)
    groups = json.loads(Path(fn).read_text())["blocks"]
    late = transform(w)
    b = (w >> 31 & 1).astype(bool)
    c = (late >> 31 & 1).astype(bool)
    eq = ((late >> 25 ^ late >> 31) & 1) == 0
    sigma = (late >> 32 & 1).astype(bool)
    assert np.array_equal(b ^ c, sigma & eq)
    f = flags(late, groups)
    assert not np.any(f & ~eq)
    assert np.array_equal(actual, b ^ f)
    assert np.array_equal(actual, c ^ (eq & sigma) ^ f)
    details = {}
    for label, p in [
        ("same_forms_early", b ^ flags(w, groups)),
        ("late_without_memory", c ^ f),
        ("actual", actual),
    ]:
        e = np.where(p, e1, e0)
        m = tol - abs(e)
        ratio = abs(e) / tol
        details[label] = dict(
            violations=int((m < 0).sum()),
            min_ticks=int(m.min()),
            min_x=int(m.argmin() + 1),
            min_turns=float(m.min() / 2**64),
            worst_ratio=float(ratio.max()),
            worst_x=int(ratio.argmax() + 1),
            changed_vs_parent_bit=int((p ^ b).sum()),
        )
    assert not details["actual"]["violations"]
    scan = schedules(w, abs(e0) > tol, abs(e1) > tol, groups)
    assert scan["full_late"][2] == details["late_without_memory"]["violations"]
    assert scan["full_early"][1] == details["same_forms_early"]["violations"]
    print(
        json.dumps(
            dict(
                sha256=hashlib.sha256(Path(candidate).read_bytes()).hexdigest(),
                scope="all x, all zero HMR, exact KMB",
                inputs=N,
                changed_tap=int((b ^ c).sum()),
                folded_control_errors=0,
                checks=details,
                scan=scan,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    evaluate(*sys.argv[1:])
