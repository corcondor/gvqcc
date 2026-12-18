"""Envelope of the top two ANF degrees, evaluated on reachable states of 1386.140625 (L21091)."""

import hashlib
import sys
from pathlib import Path
from itertools import combinations
from functools import lru_cache

import kickmix
import numpy as np


def states():
    if not __debug__:
        raise RuntimeError("assertions required")
    path = Path(sys.argv[1])
    assert hashlib.sha256(path.read_bytes()).hexdigest() in (
        "5fcdab1568a4a20df307a9ccc4f45e0f4b7c691abe1058a4d0f3c850cef7c313",
    )
    lines = str(kickmix.Circuit.from_file(str(path))).splitlines()
    x = np.arange(1, 3133453, dtype=np.uint32)
    one = (1 << len(x)) - 1
    q = [
        int.from_bytes(np.packbits((x >> i) & 1, bitorder="little"), "little")
        for i in range(22)
    ] + [0] * 14
    # All HMR outcomes zero. Signs and Z rotations leave the data unchanged.
    bit = [False] * 6112
    stack = [True]
    snapshots = {}
    for i, line in enumerate(lines, 1):
        if i in [18277, 21091]:
            snapshots[i] = q.copy()
        if i == 21091:
            assert line == "CX q7 q26"
            break
        op, *a = line.split()
        enabled = stack[-1]
        if "if" in a:
            enabled = enabled and bit[int(a[-1][1:])]
            a = a[:-2]
        if op == "PUSH_CONDITION":
            stack.append(enabled)
        elif op == "POP_CONDITION":
            stack.pop()
        elif enabled and op in ["X", "CX", "CCX", "CSWAP", "SWAP", "HMR", "BIT_INVERT"]:
            args = [int(v[1:]) for v in a]
            target = args[-1]
            if op == "HMR":
                q[args[0]] = 0
                bit[target] = False
            elif op == "BIT_INVERT":
                bit[target] = not bit[target]
            elif op in ["CSWAP", "SWAP"]:
                j, k = args[-2:]
                v = q[j] ^ q[k]
                if op == "CSWAP":
                    v &= q[args[0]]
                q[j] ^= v
                q[k] ^= v
            else:
                v = one
                for j in args[:-1]:
                    v &= q[j]
                q[target] ^= v
    return snapshots, one


def pack(q, labels):
    v = np.zeros(3133452, dtype=np.uint32)
    for i, k in enumerate(labels):
        b = q[k].to_bytes((len(v) + 7) // 8, "little")
        v |= (
            np.unpackbits(np.frombuffer(b, dtype=np.uint8), bitorder="little")[
                : len(v)
            ].astype(np.uint32)
            << i
        )
    return v


def col(x):
    return int.from_bytes(np.packbits(x, bitorder="little"), "little")


D = [35, 16, 34, 21, 18, 1, 27]

Y = [23, 26, 8, 20, 12, 33, 10, 5, 6, 11, 2, 19, 4, 3, 0, 32, 22, 31, 25, 29, 24]


def piv(B, v, k=0):
    while v:
        j = v.bit_length()
        if j not in B:
            B[j] = v, k
            return None
        a, b = B[j]
        v ^= a
        k ^= b
    return k


def eq(X, k=8, n=14):
    B = {}
    W = []
    for d in range(k + 1):
        for t in combinations(range(n), d):
            z = sum(1 << i for i in t)
            v = col((X & z) == z)
            if d < k:
                piv(B, v)
            else:
                W.append((z, v))
    A = [0] * len(X)
    h = 0
    for j in range(len(X)):
        if j + 1 not in B:
            A[j] = 1 << h
            h += 1
        else:
            t = B[j + 1][0] ^ (1 << j)
            while t:
                A[j] ^= A[(t & -t).bit_length() - 1]
                t &= t - 1
    print("dimensions", len(X), len(B), h)
    return A, h, W


def ker(V, n):
    B = {}
    for v in V:
        piv(B, v)
    out = []
    for i in range(n):
        if i + 1 in B:
            continue
        z = 1 << i
        for k in sorted(B):
            z ^= ((B[k][0] & z).bit_count() & 1) << (k - 1)
        out.append(z)
    return out


def contract(T, p, e):
    H = {}
    for m, u in T.items():
        v = m & p
        while v:
            s = v & -v
            if not ((m ^ s) & e):
                H[m ^ s] = H.get(m ^ s, 0) ^ u
            v ^= s
    return {m: v for m, v in H.items() if v}


def check(T, b):
    Q = {}
    for v in T.values():
        piv(Q, v)
    return piv(Q.copy(), b) is not None


def project(A, x):
    v = 0
    while x:
        v ^= A[(x & -x).bit_length() - 1]
        x &= x - 1
    return v


def top(A, W, h):
    return {m: v for m, u in W if (v := project(A, u))}, project(A, col(h))


def test(T, b, R, k=8):
    def f(v):
        return sum(
            ((u & v).bit_count() & 1) << i for i, (u, _) in enumerate(R.values())
        )

    M = {m: r for m, t in T.items() if (r := f(t))}
    y = f(b)
    if not y:
        print("no obstruction at this slice", flush=True)
        return
    count = [0] * k
    tested = [0] * k

    def search(T, pivots=0, level=0):
        if level == k:
            return True
        for p in range(1, 1 << (15 - k + level)):
            if p & pivots:
                continue
            tested[level] += 1
            e = p & -p
            H = contract(T, p, e)
            if not check(H, y):
                continue
            count[level] += 1
            if search(H, pivots | e, level + 1):
                return True
        return False

    result = search(M)
    print("wedge", result, "tested", tested, "alive", count, flush=True)
    return result


def tables(m):
    q = m[21091]
    u = pack(q, D + Y)
    flags = pack(q, [13, 17, 28])
    unique, ix = np.unique(u, return_inverse=True)
    bits = np.zeros(len(unique), np.uint16)
    np.bitwise_or.at(bits, ix, 1 << flags)
    print("8 flags, common D and full Y:", np.count_nonzero(bits == 255))
    assert np.count_nonzero(bits == 255) > 0
    v = np.unique(pack(q, D + Y[:7] + [7, 13, 17, 28]))
    x, g = np.unique(v % 32768, return_inverse=True)
    X = x % 16384
    h = x >> 14
    assert len(np.unique(X)) == len(x)
    labels = []
    for i in range(8):
        bits = np.zeros(len(X), np.uint16)
        np.bitwise_or.at(bits, g, 1 << ((v >> 15) ^ (i * h[g])))
        labels.append(bits)
    return X, h, labels


def enum(
    T,
    b,
    n=15,
    k=8,
):
    cnt = [0] * k
    tried = [0] * k
    sol = []

    def ext(T, pv=0, p=()):
        j = len(p)
        if j == 4:
            sol.append(p)

            return
        for w in range(1 << pv.bit_length(), 1 << (n - k + 1 + j)):
            if w & pv:
                continue
            tried[j] += 1
            e = 1 << (w.bit_length() - 1)
            H = contract(T, w, e)
            if not check(H, b):
                continue
            cnt[j] += 1
            if sum(cnt) % 1000 == 0:
                print("cnt", cnt, "tried", tried, flush=True)

            ext(H, pv | e, p + (w,))

    ext(T)
    print("final", cnt, tried)
    return sol


def prep(S, out):
    B = {}
    C = {}

    for d in range(9):
        for ss in combinations(range(15), d):
            m = sum(1 << j for j in ss)
            u = col((S & m) == m)
            while u and u.bit_length() in B:
                u ^= B[u.bit_length()][0]
            if d < 7:
                if u:
                    piv(B, u)
            else:
                C[m] = u
        if d == 6:
            assert len(B) == 7909
            print("rank6", len(B))
            A = [0] * len(S)
            h = 0
            for j in range(len(S)):
                if j + 1 not in B:
                    A[j] = 1 << h
                    h += 1
                else:
                    v = B[j + 1][0] ^ (1 << j)
                    while v:
                        A[j] ^= A[(v & -v).bit_length() - 1]
                        v &= v - 1
            print("h", h)

        if d >= 7:
            for m in C:
                if m.bit_count() == d:
                    C[m] = project(A, C[m])
            print("d", d, "nz", len([v for v in C.values() if v]))
    return C, project(A, col(out))


def lift(C, p):  # C'(m) = C(p*x^m)
    H = {}
    for m, v in C.items():
        if (m & p).bit_count() & 1:
            H[m] = H.get(m, 0) ^ v
        a = m & p
        while a:
            l = a & -a
            H[m ^ l] = H.get(m ^ l, 0) ^ v
            a ^= l
    return {m: v for m, v in H.items() if v}


def power(C, p):
    for i, w in enumerate(p):
        C = {m: v for m, v in lift(C, w).items() if m.bit_count() <= 7 - i}
    return C


def double_test(S, out):
    # Columns in the quotient by degree <= 6. Then quotient by degree 7 as well.
    C, h = prep(S, out)
    C = {m: v for m, v in C.items() if v}
    C7 = {m: v for m, v in C.items() if m.bit_count() == 7}
    B = {}
    for v in C7.values():
        piv(B, v)

    # A canonical quotient map needs all pivot coordinates cleared.
    def reduced(v):
        a = 0
        while v:
            j = v.bit_length()
            if j in B:
                v ^= B[j][0]
            else:
                a |= 1 << (j - 1)
                v ^= 1 << (j - 1)
        return a

    T = {m: u for m, v in C.items() if m.bit_count() == 8 and (u := reduced(v))}
    b = reduced(h)
    assert b and len(T) == 1547
    print("dimension mod degree <= 7", 2509 - len(B), "nonzero columns", len(T))
    P = enum(T, b)
    assert len(P) == 976

    @lru_cache(800)
    def neighbors(p):
        c = C7
        for w in p:
            c = contract(c, w, 0)
        return list(c.values())

    def filter_two_layers(P):
        R = []
        for j, p in enumerate(P):
            M = {}
            for w in combinations(p, len(p) - 2):
                for u in neighbors(w):
                    piv(M, u)
            # Use Boolean multiplication, retaining overlaps that lower degree 8 to degree 7.
            for m, u in power(C, p).items():
                if m.bit_count() == 8 - len(p):
                    piv(M, u)
            if piv(M, h) is not None:
                R.append(p)
            if (j + 1) % 200 == 0:
                print("tested", j + 1, "alive", len(R), flush=True)
        print("two layers", len(P), "survivors", len(R), R[:3])
        return R

    R = filter_two_layers(P)
    assert R == [(223, 328, 547, 1149)]
    U = []
    for p in R:
        pv = 0
        D = T
        for w in p:
            e = 1 << (w.bit_length() - 1)
            pv |= e
            D = contract(D, w, e)
        for w in range(1 << pv.bit_length(), 1 << (15 - 8 + 1 + len(p))):
            if w & pv:
                continue
            e = 1 << (w.bit_length() - 1)
            if check(contract(D, w, e), b):
                U.append(p + (w,))
    assert len(U) == 16
    print("fifth extensions", [q[-1] for q in U])
    left = filter_two_layers(U)
    assert not left
    return left


def run(m):
    X, h, labels = tables(m)
    A, d, W = eq(X)
    T, b = top(A, W, h)
    for i, bits in enumerate(labels):
        R = {}
        z = []
        for j in range(8):
            a = ker([A[t] for t in np.flatnonzero((bits >> j & 1) == 0)], d)
            z.append(len(a))
            for y in a:
                piv(R, y)
        print("mask", i, z, len(R), flush=True)
        result = test(T, b, R)
        if i < 4:
            assert result is False
        else:
            assert result is None
            f = ((X >> 13) ^ (X >> 2)) & 1
            I = ((bits >> ((i - 4) + (8 - i) * f)) & 1) != 0
            rr = {}
            rows = ker([A[t] for t in np.flatnonzero(~I)], d)
            for y in rows:
                piv(rr, y)
            print("inclined affine slice", i, "support", I.sum(), "dual", len(rr))
            assert test(T, b, rr) == (i == 4)
    # Leave the last flag free instead of substituting an affine function.
    a = labels[4] & 1 == 1
    c = labels[4] & 16 == 16
    S = np.concatenate([X[a], X[c] + 16384])
    out = np.concatenate([h[a], h[c]])
    print("15 variables", len(S))
    assert len(S) == 10418
    result = double_test(S, out)
    assert not result
    print(
        "PASS: all eight masks exclude restoration with seven or fewer ANDs on the stated coordinates"
    )


if __name__ == "__main__":
    run(states()[0])
