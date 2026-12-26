"""Construct or verify the P22 intermediate certificates for Chemistry ANGLE."""
import argparse
import hashlib
import itertools
import json
import os
import random
import subprocess
from functools import reduce
from operator import xor
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
PARENT = Path(os.getenv("ANGLE_PARENT", ROOT.parent / "pr697" / "base"))
DIGEST = "1f83fa82a8ce8c6d2725a28519caffac54e36e4e21d105085c090fad282768c6"
U = (8, 16, 24, 32, 64, 96)
# first seed, raw count flag, shortlist threshold, min rank, refinement rounds
REPLAY = {1: (2888, 1, 88, 85, 4), 5: (1254, 0, 87, 84, 3),
          7: (2018, 0, 87, 84, 3), 11: (2562, 1, 88, 85, 4)}


def ids(x):
    while x:
        a = x & -x
        yield a.bit_length() - 1
        x ^= a


def apply(A, mask):
    return reduce(xor, (A[i] for i in ids(mask)), 0)


def eliminate(B, x, m=0, add=False):
    while x:
        j = x.bit_length() - 1
        if j not in B:
            if add:
                B[j] = x, m
            break
        y, t = B[j]
        x ^= y
        m ^= t
    return x, m


def basis(A):
    B = {}
    for i, x in enumerate(A):
        eliminate(B, x, 1 << i, True)
    return B


def rank(A):
    return len(basis(A))


def orth(A, n):
    B = basis(A)
    out = []
    for k in range(n):
        if k in B:
            continue
        t = 1 << k
        for i in sorted(B):
            t |= ((B[i][0] & t).bit_count() & 1) << i
        out.append(t)
    return out


def tensor(u, t):
    return sum(u << (7 * j) for j in ids(t))


def at(p, i):
    return sum(((p >> (7 * j + i)) & 1) << j for j in range(30))


def family(k):
    with np.load(PARENT / "submission.npz", allow_pickle=False) as doc:
        raw = doc["angle_words"].astype("uint8")
    assert hashlib.sha256(raw.tobytes()).hexdigest() == DIGEST
    f = raw[:, 5 * k: 5 * k + 5]
    dy = (f ^ raw[:, 5 * k - 5: 5 * k]).astype("int64")
    assert np.all((dy >> 6) == ((dy >> 5) & 1))
    tags = (((f >> 6) ^ (f >> 5)) & 1) @ (1 << np.arange(5))
    delta = [int(x) for x in ((dy & 63) @ (1 << (6 * np.arange(5))))]
    rm = {}
    for a in range(1219):
        b = 1 | ((a & 15) << 1) | (((a >> 7) & 1) << 5) | (int(tags[a]) << 6)
        p1 = (a >> 10) & ((b & 888).bit_count() & 1)
        p2, p3 = (a >> 5) & p1, (a >> 6) & p1
        lo = ((a >> 4) & 7) ^ (p2 << 1) ^ (p3 << 2)
        rm.setdefault((a & ~112, p1, p2, p3), {})[lo] = a
    rows = [d for _, d in sorted(rm.items(), key=lambda t: (-len(t[1]), t[0]))]
    assert [sum(len(d) == i for d in rows) for i in (8, 4, 2, 1)] == [134, 10, 52, 3]
    # The first four-point row uses its column 0 for all missing columns.
    M = [reduce(xor, (tensor(1 << (lo - 1), delta[d.get(lo, d[0])] ^ delta[d[0]])
                      for lo in range(1, 8)), 0) for d in rows[:135]]
    D = [m ^ M[0] for m in M[1:]]
    Z = [orth(D + [1 << (j * 7 + i) for j in range(30) for i in (h, h + 1)], 210)
         for h in (5, 3)]
    assert rank(D) == 134 and list(map(len, Z)) == [16, 16]
    return D, Z


def intersection(X, Y):
    """Find 90 elements independent in both binary vector matroids."""
    n = len(X)
    I = 0
    A, B = {}, {}
    for i in range(n):
        if eliminate(A, X[i])[0] and eliminate(B, Y[i])[0]:
            eliminate(A, X[i], 1 << i, True)
            eliminate(B, Y[i], 1 << i, True)
            I |= 1 << i
    while I.bit_count() < 90:
        free = ((1 << n) - 1) ^ I
        to_y, to_x = {}, {i: 0 for i in ids(I)}
        src, sink = 0, 0
        for i in ids(free):
            x, u = eliminate(A, X[i])
            y, v = eliminate(B, Y[i])
            if x:
                src |= 1 << i
            if y:
                sink |= 1 << i
            to_y[i] = v
            for j in ids(u):
                to_x[j] |= 1 << i
        # A shortest alternating path exchanges selected and unselected items.
        S = seen = src
        path = {i: 0 for i in ids(src)}
        while S and not (S & sink):
            nxt = 0
            for i in ids(S):
                W = (to_x[i] if I >> i & 1 else to_y[i]) & ~seen
                for j in ids(W):
                    path[j] = path[i] | (1 << i)
                nxt |= W
                seen |= W
            S = nxt
        if not S:
            break
        j = next(ids(S & sink))
        I ^= path[j] | (1 << j)
        A, B = {}, {}
        for i in ids(I):
            x = eliminate(A, X[i], 1 << i, True)[0]
            y = eliminate(B, Y[i], 1 << i, True)[0]
            assert x and y
    return list(ids(I))


def complete(prefix, pt, rng):
    T = basis(tensor(p, t) for u, v, t in prefix for p in (u, v))
    assert len(T) == 180
    for _ in range(15):
        B, extra = T.copy(), []
        pairs = list(itertools.combinations(U, 2))
        rng.shuffle(pairs)
        for u, v in pairs:
            if len(extra) == 4:
                return prefix + extra
            ker = orth(pt[u] + pt[v], 30)
            trials = [apply(ker, rng.randrange(1 << len(ker))) for _ in range(12)]
            for t in ker + trials:
                x, y = tensor(u, t), tensor(v, t)
                if all(eliminate(B, w)[0] for w in (x, y, x ^ y)):
                    eliminate(B, x, add=True)
                    eliminate(B, y, add=True)
                    extra.append((u, v, t))
                    break
        if len(extra) == 4:
            return prefix + extra
    return None


def verify(doc, k, D, Z):
    assert doc["bank"] == k and doc["mask"] == 888
    P, G = doc["dual"], doc["gates"]
    assert len(P) == rank(P) == 22 and len(G) == 94
    for i in range(2):
        assert rank(Z[i] + P[11 * i: 11 * i + 11]) == 16
    assert all(u in U and 0 < v < 128 and 0 < t < (1 << 30) for u, v, t in G)
    assert all(v & 7 for _, v, _ in G[:90])
    assert all(v in U for _, v, _ in G[90:])
    assert rank(tensor(u, t) for u, _, t in G[:90]) == 90
    assert rank(tensor(v & 7, t) for _, v, t in G[:90]) == 90
    W = [tensor(p, t) for u, v, t in G for p in (u, v)]
    assert all((p & w).bit_count() % 2 == 0 for p in P for w in W)
    B = basis(W)
    assert len(B) == 188 and all(not eliminate(B, d)[0] for d in D)


def solve(k, D, Z, first, count):
    seed, raw, threshold, floor, rounds = REPLAY[k]
    command = [str(ROOT / "search"), str(first if first is not None else seed),
               str(count), str(raw), str(threshold), str(floor), str(rounds)]
    data = []
    for z in Z:
        data.append(str(len(z)))
        data.extend(" ".join(str(at(v, j)) for j in range(7)) for v in z)
    proc = subprocess.run(command, input="\n".join(data) + "\n", text=True,
                          stdout=subprocess.PIPE, check=True)
    for line in proc.stdout.splitlines():
        s, rnd, side, z, c, *a = map(int, line.split())
        P = [apply(Z[j // 11], v) for j, v in enumerate(a[6:])]
        assert len(P) == rank(P) == 22
        rows = [[at(p, j) for j in range(7)] for p in P]
        pt = [[apply(row, i) for row in rows] for i in range(128)]
        G, counts = [], []
        for u in U:
            n = len(G)
            for v in range(1, 128):
                if v & 7 and v < (v ^ u):
                    G.extend((u, v, t) for t in orth(pt[u] + pt[v], 30))
            counts.append(len(G) - n)
        assert counts == a[:6]
        X = [tensor(u, t) for u, v, t in G]
        Y = [tensor(v & 7, t) for u, v, t in G]
        I = intersection(X, Y)
        if len(I) != 90:
            continue
        gates = complete([G[i] for i in I], pt, random.Random(10000 * k + s))
        if gates:
            doc = dict(bank=k, mask=888, seed=s, round=rnd, side=side, z=z, c=c,
                       counts=counts, dual=P, gates=gates)
            verify(doc, k, D, Z)
            return doc
    raise RuntimeError(f"Bank {k}: no certificate in these search seeds")


def main():
    if not __debug__:
        raise SystemExit("Run without Python -O to enable certificate checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bank", type=int, choices=REPLAY)
    p.add_argument("--verify", action="store_true", help="Check saved certificates only")
    p.add_argument("--out", type=Path, default=ROOT)
    p.add_argument("--first", type=int, help="First seed for a separate search")
    p.add_argument("--count", type=int, default=1)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for k in ([args.bank] if args.bank else REPLAY):
        D, Z = family(k)
        loc = args.out / f"bank{k}.json"
        if args.verify:
            doc = json.loads(loc.read_text())
            verify(doc, k, D, Z)
        else:
            doc = solve(k, D, Z, args.first, args.count)
            payload = json.dumps(doc, indent=1) + "\n"
            if loc.exists() and payload != loc.read_text():
                raise FileExistsError(f"{loc} differs, choose a new --out directory")
            if not loc.exists():
                loc.write_text(payload)
        print(f"Bank {k}, seed {doc['seed']}: rank(X,Y)=(90,90), W=188, 134 differences OK")


if __name__ == "__main__":
    main()
