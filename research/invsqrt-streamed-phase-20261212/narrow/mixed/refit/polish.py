"""Clean gates using Boolean identities checked on every valid x."""

import json
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import kickmix as km
import numpy as np


def encode(w):
    with localcontext() as c:
        c.prec = 80
        return format(Decimal(w % (1 << 64)) / Decimal(1 << 63), "f")


def edit(lines, pred, angles, delta):
    P = pred
    for k, d in delta.items():
        angles[int(k)] += int(d)
    exact = {
        2: [15, 28],
        67: [119, -15],
        106: [119],
        80: [119, -15],
        54: [119, -15],
        41: [119],
        93: [119, -15],
        775: [],
        774: [],
        809: [],
        805: [],
        359: [],
    }
    for i, row in exact.items():
        check = np.zeros(3133452, dtype=np.int16)
        for j in row:
            sign = 1 if j > 0 else -1
            check += (
                np.unpackbits(P[abs(j)], bitorder="little", count=3133452).astype(
                    np.int16
                )
                * sign
            )
            angles[abs(j)] += angles[i] * sign
        assert np.array_equal(
            check, np.unpackbits(P[i], bitorder="little", count=3133452)
        )
        angles[i] = 0
    # Relations above use zero-based indices among all 812 Z_POW lines.
    # Greedily remove extra small rotations if preserving the best LP margin.
    err = np.load("err.npy")
    tol = np.load("tol.npy")
    for k, d in delta.items():
        v = np.unpackbits(P[int(k)], count=len(err), bitorder="little")
        np.add(err, int(d), where=v.view(bool), out=err)
    floor = int(np.min(tol - abs(err)))
    assert floor > 0
    removed = []
    for i in sorted(
        range(len(angles)), key=lambda j: int(np.bitwise_count(P[j]).sum())
    ):
        a = ((angles[i] + (1 << 63)) % (1 << 64)) - (1 << 63)
        if not a or abs(a) > 2**41:
            continue
        m = np.unpackbits(P[i], count=len(err), bitorder="little").view(bool)
        if np.all(abs(err[m] - a) <= tol[m] - floor):
            err[m] -= a
            removed.append(i)
            angles[i] = 0
    print("retuned margin and removed", floor, removed, flush=True)
    changed = []
    i = 0
    for l in lines:
        if l.startswith("Z_POW"):
            w = angles[i] % (1 << 64)
            i += 1
            if not w:
                continue
            l = l.split()[0] + " " + l.split()[1] + " " + encode(w)
        changed.append(l)
    assert i == len(angles)
    return changed


def wire(a):
    return int(a[1:])


def drop(lines):
    # Omit wires that have only been written since their last reset and have no fanout before erasure.
    reads = [True] * 22 + [False] * 12
    write = [[] for _ in range(34)]
    gone = set()
    for i, l in enumerate(lines):
        g, *a = l.split()
        v = [wire(w) for w in a if w.startswith("q")]
        # Treat each CZ after an HMR as a real read of its two controls.
        if not v:
            continue
        if g == "HMR":
            t = v[0]
            if not reads[t]:
                gone.update(write[t])
                gone.add(i)
                j = i + 1
                while j < len(lines) and lines[j].startswith("CZ "):
                    gone.add(j)
                    j += 1
            reads[t] = False
            write[t] = []
        elif g in ["X", "CX", "CCX"]:
            write[v[-1]].append(i)
            for j in v[:-1]:
                reads[j] = True
        else:
            for j in v:
                reads[j] = True
    changed = []
    b = -1
    for i, l in enumerate(lines):
        if i in gone:
            continue
        if l.startswith("HMR "):
            b += 1
        if l.startswith(("HMR ", "CZ ")):
            l = l.rsplit(" ", 1)[0] + f" b{b}"
        changed.append(l)
    return changed


def simplify(lines):
    # Try an affine function of the other wires on a small sample. Accept a
    # rewrite only after checking equality on packed words for every input.
    N = 3133452
    ones = (1 << N) - 1
    x = np.arange(1, N + 1, dtype=np.uint32)

    def pack(row):
        return int.from_bytes(np.packbits(row, bitorder="little"), "little")

    q = [pack((x >> i) & 1) for i in range(22)] + [0] * 12 + [ones]
    sample = np.r_[np.arange(160), np.random.default_rng(1).choice(N, 256)].astype(int)
    xs = x[sample]
    small = [pack((xs >> i) & 1) for i in range(22)] + [0] * 12 + [(1 << len(xs)) - 1]

    def affine(test, full, avoid):
        table = {}
        for i, z in enumerate(small):
            if i in avoid:
                continue
            vec = 1 << i
            while z:
                p = z.bit_length()
                if p not in table:
                    table[p] = (z, vec)
                    break
                row, idx = table[p]
                z ^= row
                vec ^= idx
        v = 0
        while test:
            p = test.bit_length()
            if p not in table:
                return None
            row, idx = table[p]
            test ^= row
            v ^= idx
        args = [i for i in range(35) if v >> i & 1]
        for i in args:
            full ^= q[i]
        return args if not full else None

    def add(v, t):
        return [f"CX q{i} q{t}" if i != 34 else f"X q{t}" for i in v]

    out = []
    counts = {"CCX": 0, "CSWAP": 0}
    for line in lines:
        g, *args = line.split()
        v = [wire(w) for w in args if w.startswith("q")]
        rep = [line]
        if g in ("CCX", "CSWAP"):
            a, b, c = v
            val = q[a] & (q[b] if g == "CCX" else q[b] ^ q[c])
            m = small[a] & (small[b] if g == "CCX" else small[b] ^ small[c])
            vars = affine(m, val, [c] if g == "CCX" else [b, c])
            if vars is not None:
                rep = add(vars, c) + (add(vars, b) if g == "CSWAP" else [])
                counts[g] += 1
            q[c] ^= val
            small[c] ^= m
            if g == "CSWAP":
                q[b] ^= val
                small[b] ^= m
        elif g in ("X", "CX"):
            a = 34 if g == "X" else v[0]
            q[v[-1]] ^= q[a]
            small[v[-1]] ^= small[a]
        elif g == "HMR":
            q[v[0]] = small[v[0]] = 0
        else:
            assert g in ("APPEND_TO_REGISTER", "REGISTER", "Z_POW", "CZ")
        out.extend(rep)
    print("affine replacements", counts, flush=True)
    return out


def main(source, patch, dest):
    lines = str(km.Circuit.from_file(source)).splitlines()
    pred = np.load("P.npy", mmap_mode="r")
    angles = json.loads(Path("angles.json").read_text())
    changes = json.loads(Path(patch).read_text())
    lines = edit(lines, pred, angles, changes)
    lines = simplify(lines)
    while True:
        prev = len(lines)
        lines = drop(lines)
        if prev == len(lines):
            break
    c = km.Circuit("\n".join(lines) + "\n")
    print(
        "ops",
        len(c),
        "paid",
        sum(l.startswith(("CCX ", "CSWAP ")) for l in lines),
        "rot",
        sum(
            l.startswith("Z_POW ") and (Fraction(l.split()[-1]) * 4).denominator != 1
            for l in lines
        ),
    )
    c.to_file(dest, format="kmb")


if __name__ == "__main__":
    main(*sys.argv[1:])
