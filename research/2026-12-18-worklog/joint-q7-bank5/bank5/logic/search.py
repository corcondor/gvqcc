"""Bank 5 search. Run from a scratch directory containing dfthcsos/ and compiled binaries."""

import itertools
import json
import struct
import subprocess
import numpy as np
from collections import Counter
from functools import reduce
from operator import xor
from pathlib import Path
from random import Random

N = 1219
F = (1 << N) - 1
WW = np.load("dfthcsos/submission.npz")["angle_words"]


def simulate(k, save=False):
    raw = Path(f"dfthcsos/angle_k_{k}.kmb").read_bytes()
    c = {}
    p = 16 + struct.calcsize("<4I9Q")
    while p < len(raw):
        kind, size = struct.unpack_from("<QQ", raw, p)
        p += 16
        c[kind] = raw[p : p + size]
        p += size
    rd = {i: iter(struct.iter_unpack("<I", c[i])) for i in range(2, 8)}
    q = addr + getwords(k - 1) + [0] * 82
    tr = []
    for i, w in enumerate(c[1]):
        op = w & 127
        wires = tuple(
            next(rd[h])[0] for h in [(), (7,), (5, 6), (2, 3, 4)][(op >> 4) & 3]
        )
        if op == 17:
            q[wires[0]] ^= F
        elif op == 33:
            q[wires[1]] ^= q[wires[0]]
        elif op == 49:
            a, b, t = wires
            z = q[a] & q[b]
            tr.append((i, wires, q[a], q[b], z))
            q[t] ^= z
        elif op == 80:
            q[wires[0]] = 0
        else:
            assert op in (0, 16, 32)
    return q, tr, None, None, None


def mask(a):
    return int.from_bytes(
        np.packbits(np.asarray(a, dtype=np.uint8), bitorder="little"), "little"
    )


def XX(it):
    return reduce(xor, it, 0)


def ids(x):
    while x:
        l = x & -x
        yield (l.bit_length() - 1)
        x ^= l


def red(B, v, m=0, add=False):
    while v:
        k = v.bit_length() - 1
        if k not in B:
            if add:
                B[k] = (v, m)
            break
        w, r = B[k]
        v ^= w
        m ^= r
    return (v, m)


def add(B, v, m=0):
    return red(B, v, m, True)


def bs(X):
    B = {}
    for j, v in enumerate(X):
        add(B, v, 1 << j)
    return B


def apply(X, x):
    return XX((X[j] for j in ids(x)))


def rank(X):
    return len(bs(X))


def getwords(k):
    if k < 0:
        return [0] * 35
    return [mask(WW[:, 5 * k + i // 7] >> i % 7 & 1) for i in range(35)]


addr = [mask((np.arange(N) >> i) & 1) for i in range(11)]


def Dwords(k):
    return [x ^ y for x, y in zip(getwords(k - 1), getwords(k))]


def delta(k):
    return Dwords(k) if k == 0 else [x for j, x in enumerate(Dwords(k)) if j % 7 != 6]


def null(vec):
    b = {}
    k = []
    for i, v in enumerate(vec):
        a, m = add(b, v, 1 << i)
        if not a:
            k.append(m)
    return k


def dot(a, b):
    return (a & b).bit_count() & 1


def mat(V, n):
    return [XX((1 << i for i, v in enumerate(V) if v >> j & 1)) for j in range(n)]


def orth(V, n):
    return null(mat(V, n))


def vals(B):
    h = [0]
    for b in B:
        h += [x ^ b for x in h]
    return h


def col(v, x):
    return sum(((v >> x * 16 + t * 128 & 65535) << 16 * t for t in range(10)))


def sep(v):
    c = col(v, 0)
    return [(col(v, x) ^ c) & (1 << 144) - 1 for x in range(1, 8)]


def tensor(k):
    q, tr, ph, hist, events = simulate(k, save=True)
    init = getwords(k - 1)
    orig = (
        [F] + addr + [init[i * 7 + 5] ^ init[i * 7 + 6] for i in range(5)]
        if k
        else [F] + addr
    )
    B = bs(orig + [t[-1] for t in tr])
    S = [red(B, x) for x in delta(k)]
    assert not any((e for e, h in S))
    out = mat([r for e, r in S], len(tr) + len(orig))[len(orig) :]
    L = [(i, t[1][-1], t[2], t[3], out[i]) for i, t in enumerate(tr) if t[1][-1] < 46]

    def lo(f):
        return sum((((f ^ f >> 16 * i) & 1) << i - 1 for i in range(1, 8)))

    w = [(lo(a), lo(b), r) for i, t, a, b, r in L]
    T = [v * sum((1 << 7 * i for i in ids(r))) for a, b, r in w for v in (a, b)]
    print(
        k,
        "D",
        rank(delta(k)),
        "N",
        len(L),
        "wt",
        Counter((rank([a, b]) for a, b, r in w)),
        "rkT",
        rank(T),
        "rkout",
        rank([r for a, b, r in w]),
        "H",
        rank([col(y, 0) for i, t, a, b, r in L for y in (a, b)]),
    )
    return (T, w, L)


def spread(a, s, n=7):
    return XX((a << i * n for i in ids(s)))


def express(B, v):
    r, m = red(B, v)
    assert not r
    return m


def data(k=5):
    tr = simulate(k)[1]
    T, w, L = tensor(k)
    s = [s for a, b, s in w]
    orig = (
        [F]
        + addr
        + [getwords(k - 1)[i * 7 + 5] ^ getwords(k - 1)[i * 7 + 6] for i in range(5)]
    )
    free = [col(v, 0) for v in orig if not any(sep(v))]
    Y = [col(z, 0) for i, t, a, b, r in L for z in (b, a)]
    base = [
        col(z, 0) for i, (pc, w0, a, b, z) in enumerate(tr) if i >= 4 and w0[2] >= 46
    ]
    U = orth(free + Y, 160)
    assert len(U) == 16
    return (tr, T, w, s, Y, U, free, base)


def decomp(T, Y, W, c, drop):
    K = null([spread(c, 1 << j) for j in range(30)] + T)
    C = {}
    D = []
    for v in K:
        h, t = add(C, v >> 30 + drop * 2 & 3, v)
        if not h:
            D.append(t >> 30)
    if len(C) < 2:
        return
    a, b = [express(C, 1 << j) >> 30 for j in (0, 1)]
    A = [
        u ^ (a >> i & 1) * Y[drop * 2] ^ (b >> i & 1) * Y[drop * 2 + 1]
        for i, u in enumerate(Y)
    ]

    def cross(x, y):
        return XX(
            (
                g
                for j, g in enumerate(W)
                if (x >> 2 * j & y >> 2 * j + 1 ^ x >> 2 * j + 1 & y >> 2 * j) & 1
            )
        )

    return (D, A, cross)


def basis(V):
    return [v for v, r in bs(V).values()]


class Pair:

    def __init__(self):
        tr, T, w, W, Y, U, free, base = data(5)
        V = free + base[:77]
        D, A, F = decomp(T, Y, W, 16, 0)
        G0 = [apply(D, r) for r in [4, 10, 16, 32, 64, 128]]
        R = [[F(a, b) for b in G0] for a in G0]
        B = basis(sum(R, []))
        planes = []
        for c in range(1, 8):
            M = [
                sum((dot(express(bs(B), a), c) << i for i, a in enumerate(r)))
                for r in R
            ]
            if rank(M) == 2:
                planes.extend(basis(M))
        assert rank(planes) == 6
        P = mat(planes, 6)
        G = [apply(G0, express(bs(P), 1 << j)) for j in range(6)]
        B = [F(G[i], G[i + 1]) for i in [0, 2, 4]]
        assert all(
            (
                F(G[i], G[j]) == (B[i // 2] if i ^ j == 1 else 0)
                for i, j in itertools.combinations(range(6), 2)
            )
        )
        B.append(W[72])
        for i in range(30):
            if red(bs(B), 1 << i)[0]:
                B.append(1 << i)
        assert len(B) == 30
        proj = [express(bs(B), r) for r in W]
        self.proj = proj
        Ymask = mat(U, 160)

        def compress(d):
            low = d & (1 << 48) - 1
            return d >> 64 | low << 416

        def vec(H):
            return compress(
                XX(
                    (
                        spread(sum((dot(t, g) << j for j, g in enumerate(U))), c, 16)
                        for t, c in zip(H, proj)
                    )
                )
            )

        target = vec(
            [y & a ^ x & b for y, a, x, b in zip(Y[::2], Y[1::2], A[::2], A[1::2])]
        )

        def deriv(t):
            col0 = []
            deriv = [A[i ^ 1] if t >> i & 1 else 0 for i in range(190)]
            der = [
                XX((z for i, z in enumerate(deriv) if proj[i // 2] >> g & 1))
                for g in range(30)
            ]
            v = [compress(spread(y, x, 16)) for x, y in zip(mat(der, 160), Ymask)]
            return [apply(v, h) for h in V]

        L = [deriv(t) for t in G]
        self.V = V
        self.G = G
        self.A = A
        self.U = U
        self.L = L
        self.target = target
        self.Y = Y
        self.W = W
        self.D = D
        self.F = F
        for j in range(3):
            h = [*L[2 * j + 1], *sum([l for i, l in enumerate(L) if i // 2 != j], [])]
            M = (1 << 416) - 1
            print(
                "pair",
                j,
                "ranklin",
                rank([v & M for v in h]),
                "target",
                red(bs([v & M for v in h]), target & M)[0].bit_count(),
                flush=True,
            )
        print("rk", rank(sum(L, [])), "lin", rank([v & M for v in sum(L, [])]))


class Cond(Pair):

    def __init__(p):
        super().__init__()
        p.colU = mat(p.U, 160)

    def sol(p, t, value):
        v, order, a, D, q = t
        x = (a ^ apply(D, value)) << 91 ^ v
        axes = [None] * 6
        for i, j in enumerate(order):
            for w in range(2):
                axes[2 * j + w] = apply(p.V, x >> 91 * (2 * i + w) & (1 << 91) - 1)
        A = p.A[:]
        for t, h in zip(p.G, axes):
            for i in ids(t):
                A[i] ^= h

        def residual(U):
            t = [
                y & a ^ x & b
                for y, a, x, b in zip(p.Y[::2], p.Y[1::2], U[::2], U[1::2])
            ]
            return XX((spread(apply(p.colU, u), q, 16) for u, q in zip(t, p.proj)))

        R = residual(A)
        assert R == (R >> 48 & 65535) << 48, hex(R)
        B = bs([apply(p.colU, u & A[144]) for u in p.V])
        A[145] ^= apply(p.V, express(B, R >> 48))
        assert not residual(A)
        return A


def linearize(p, idx, path):
    order = [idx] + [j for j in range(3) if j != idx]

    def turn(t):
        return t & (1 << 416) - 1 ^ sum(
            ((t >> 416 + 16 * j & 65535) << 416 + 16 * i for i, j in enumerate(order))
        )

    A = sum([p.L[2 * j] + p.L[2 * j + 1] for j in order], [])
    T = turn(p.target)
    C = [turn(u) for u in A]
    B = {}
    D = []
    for i, v in enumerate(C[91:], 91):
        e, h = add(B, v & (1 << 416) - 1, 1 << i)
        if not e:
            D.append(h)

    def lift(c):
        e, h = red(B, c & (1 << 416) - 1)
        assert not e
        return h

    base = lift(T)
    m = (1 << 91) - 1
    R = [lift(C[i]) ^ 1 << i for i in range(1, 91)] + [
        d for d in D if not all((d >> 91 * i & m < 2 for i in range(6)))
    ]
    print("R", len(R), flush=True)

    def parts(v):
        return [apply(p.V, v >> 91 * i & m) for i in range(6)]

    def f(pv, t):
        return t >> 416 ^ XX(
            (apply(p.colU, pv[2 * i] & pv[2 * i + 1]) << 16 * i for i in range(3))
        )

    b = parts(base)
    r0 = f(b, T ^ apply(C, base))
    P = [parts(u) for u in R]
    L = [f(parts(base ^ u), T ^ apply(C, base ^ u)) ^ r0 for u in R]
    Q = [
        [
            XX(
                (
                    apply(p.colU, a & d ^ b & c) << 16 * i
                    for i, (a, b, c, d) in enumerate(
                        zip(u[::2], u[1::2], v[::2], v[1::2])
                    )
                )
            )
            for v in P
        ]
        for u in P
    ]
    assert all((not q & 65535 for l in Q[90:] for q in l[90:]))
    with open(path, "w") as out:
        print(len(R), 90, r0, file=out)
        print(*L, file=out)
        for r in Q:
            print(*r, file=out)
    with open(path + ".json", "w") as out:
        json.dump([base, R, order], out)


def decode(p, path, mask):
    b, R, order = json.load(open(path + ".json"))
    v = b ^ apply(R, mask)
    return p.sol((v & (1 << 91) - 1, order, v >> 91, [], None), 0)


def high(y):
    return (
        XX(
            (
                (y >> 16 * j & 65535) * ((1 << 128) - 1) // 65535 << 128 * j
                for j in range(10)
            )
        )
        & F
    )


def maskk(x):
    return XX((1 << i for i in range(N) if x >> (i >> 4 & 7) & 1))


def first():
    W = json.load(open("output0.json"))["W"][29:]
    Y = [
        a ^ b << 64 for r, a, b, c in map(lambda x: map(int, x.split()), open("cw.out"))
    ]
    out = []
    for i, x in enumerate(Y):
        for y in Y[:i]:
            p = x | y
            if p.bit_count() > 19:
                continue
            k = rank([v for j, v in enumerate(W) if not p >> j & 1])
            out.append((k, p.bit_count(), p))
    print("best", sorted(set(out))[:5], flush=True)
    return sorted(set(out))


def auto(c, rng, count, keep=0):
    V = c["V"][:]
    W = c["W"]
    A = c["A"]
    for j in range(29, 29 + keep):
        V.extend(A[2 * j : 2 * j + 2])
    assert rank(V) == len(V)
    for j in ids(count):
        j += 29
        V.append(apply(A[2 * j : 2 * j + 2], rng.choice([1, 2, 3])))
    i = 29
    while len(V) < 110:
        if not count >> i - 29 & 1:
            for t in A[2 * i : 2 * i + 2]:
                if len(V) < 110 and red(bs(V), t)[0]:
                    V.append(t)
        i += 1
    return V


def system(k=5, path="output0.json", fixed=None):
    tr, T, w, W, Y, U, free, base = data(k)
    c = json.load(open(path))
    A = c["A"]
    V = c["V"]
    if fixed is None:
        fixed = auto(c, Random(105), first()[0][2])
    M = (1 << 144) - 1
    assert rank(fixed) == len(fixed)
    L = orth([v & M for v in fixed], 144)
    n = len(L)
    X = [maskk(t << 1) for x, y, s in w for t in (y, x)]
    C0 = [high(a) ^ x for a, x in zip(A, X)]
    E = delta(k)
    for i in range(1, 95):
        for j in ids(W[i]):
            E[j] ^= C0[2 * i] & C0[2 * i + 1]
    h = [col(v, 0) for v in E]
    dc = [(col(v, 5) ^ col(v, 0)) & M for v in E]
    care = F ^ maskk(32)
    assert (
        rank(
            [
                v & care
                for v in E
                + [high(v) for v in free + Y]
                + [maskk(1 << i) for i in range(1, 8)]
            ]
        )
        == 150
    )
    Z = [col(c, 5) for c in C0]
    CS = []
    Q = [[0] * n for i in range(n)]
    for i, u in enumerate(L):
        c0 = [dot(u, v) * M for v in h]
        for j in range(29, 95):
            a, b = A[2 * j : 2 * j + 2]
            x = dot(u, a)
            y = dot(u, b)
            v = x * Z[2 * j + 1] ^ y * Z[2 * j] ^ (x & y) * M
            for l in ids(W[j]):
                c0[l] ^= v
            for l, t in enumerate(L[:i]):
                if dot(x * b ^ y * a, t):
                    Q[i][l] ^= W[j]
                    Q[l][i] ^= W[j]
        CS.append(c0)
    p = mat(dc, 144)
    d = mat([mat0 for row in CS for mat0 in row], 144)
    lin = [[r >> 30 * i & (1 << 30) - 1 for i in range(n)] for r in d]
    return dict(path=path, n=n, L=L, fixed=fixed, cs=lin, dc=p, Q=Q)


def spec(s, name):
    with open(name + ".in", "w") as out:
        print(s["n"], file=out)
        for r in s["Q"]:
            print(*r, file=out)
        for u, b in zip(s["cs"], s["dc"]):
            print(b, *u, file=out)
    with open(name + ".json", "w") as out:
        json.dump(s, out)


def Zsol(s):
    sol = [list(map(int, line.split()))[1:] for line in open("fit.out")]
    assert len(sol) == 144 and all(sol)
    for y, row in enumerate(sol):
        for z in row:
            assert (
                not s["dc"][y]
                ^ apply(s["cs"][y], z)
                ^ XX((apply(s["Q"][i], z & (1 << i) - 1) for i in ids(z)))
            )
    rng = Random(595)
    L = s["L"]
    N = len(L)
    while True:
        Z = mat([rng.choice(o) for o in sol], N)
        K = null([sum((dot(v, w) << i for i, w in enumerate(L))) for v in Z])
        if len(K) > 0:
            break
    print("n,label rank,solution counts", N, rank(Z), Counter(map(len, sol)), len(K))
    return (Z, K)


def check(s, Z, verbose=True):
    a = json.load(open("output0.json"))
    V = a["V"]
    W = a["W"]
    L = s["L"]
    A = a["A"]
    U = a["U"]
    tr, T, w, W0, Y, U0, free, base = data(5)
    assert U == U0 and W == W0 and (V == free + base[:77])
    assert all((not red(bs(V), v)[0] for v in A[:58]))

    def lift(v):
        return high(v) ^ XX(
            (
                (v0 >> 16 * t & 65535) << 16 * 5 + 128 * t
                for v0 in [apply(Z, sum((dot(v, h) << i for i, h in enumerate(L))))]
                for t in range(9)
            )
        )

    X = [maskk(t << 1) for x, y, s0 in w for t in (y, x)]
    G0 = (
        [F] + addr + [getwords(4)[i * 7 + 5] ^ getwords(4)[i * 7 + 6] for i in range(5)]
    )
    G = G0 + [v[-1] for v in tr[:81]]
    assert rank(G) == 98
    tail = [lift(a) ^ x for a, x in zip(A, X)]
    assert rank(G + tail[2:58]) == 98
    assert all((lift(v) == high(v) for v in V))
    Gfull = G + [lift(v) for v in Y]
    assert rank(Gfull) == 151
    out = delta(5)
    for i in range(1, 95):
        p = tail[i * 2] & tail[i * 2 + 1]
        for g in ids(W[i]):
            out[g] ^= p
    assert all((not red(bs(Gfull), v)[0] for v in out))
    for k0, k1 in [(4, 5), (5, 4)]:
        g = getwords(k0)
        for i in range(1, 95):
            p = tail[2 * i] & tail[2 * i + 1]
            for j in ids(W[i]):
                g[j // 6 * 7 + j % 6] ^= p
        for j, v in enumerate(out):
            g[j // 6 * 7 + j % 6] ^= v
        for i in range(5):
            p = i * 7 + 6
            g[p] ^= getwords(k0)[p - 1] ^ g[p - 1]
        assert g == getwords(k1)
    if verbose:
        print("Both directions, 1219 points, high lifts, matched residuals.")
        profile = []
        for i in range(29, 95):
            Gpre = G + tail[58 : 2 * i + 2]
            suf = G0 + tail[2 * i :]
            prof = rank(Gpre) + rank(suf) - rank(Gpre + suf)
            profile.append(prof)
        print("Overlap after term 29..94", profile)
        print("Peak overlap +29", max(profile) + 29)
    return (tail, Gfull)


def prog():
    s = json.load(open("fit.json"))
    Z, K = Zsol(s)
    tail, Gfull = check(s, Z)
    a = json.load(open("output0.json"))
    H = s["fixed"]
    L = s["L"]
    U = a["U"]
    V = a["V"][:]
    M = (1 << 144) - 1
    pi = mat(L + U, 160)
    proj = lambda x: apply(pi, x)
    assert all((not proj(v) for v in H))
    rng = Random(761)

    def extend(H, t):
        P = mat(orth(H, 160), 160)
        for i in range(10000):
            f = apply(H, rng.getrandbits(len(H)))
            B = bs([apply(P, f & v) for v in H])
            e, g = red(B, apply(P, t))
            if not e:
                return (f, apply(H, g))
        raise ValueError

    pairs = []
    for t in H[91:]:
        f, g = extend(V, t)
        V.append(f & g)
        pairs.append((f, g))
        assert not proj(f & g)
    assert rank(H + V) == len(H)
    blocks = []
    for v0 in vals(K)[1:]:
        p0 = apply(Z, v0)
        if not p0:
            continue
        p0 ^= proj(p0) >> len(L) << 144
        assert not proj(p0)
        u, w = red(bs([proj(t & p0) for t in H]), v0)
        if u:
            continue
        f0 = apply(H, w)
        blocks.append((v0, f0, p0, None))
        break
    assert len(blocks) == 1
    R = bs([v0])
    for i in range(100):
        if len(R) == len(L):
            break
        v = rng.getrandbits(len(L))
        if not red(R, v)[0]:
            continue
        for j in range(100):
            t = apply(Z, v) ^ rng.getrandbits(16) << 144
            U = bs([proj(h & p0) | proj(h & t) << 50 for h in H])
            e, w = red(U, proj(t) ^ v0 | v << 50)
            if not e:
                f = apply(H, w)
                g = t ^ p0 ^ f & p0
                assert proj(g) == v0 and proj(f & g) == v
                add(R, v)
                blocks.append((v, f, g, v0))
                break
        else:
            continue
    assert len(blocks) == 34
    G = Gfull[:98]
    B = bs(G)

    def mix(x):
        t = apply(Z, x)
        return XX(((t >> 16 * j & 65535) << 16 * 5 + 128 * j for j in range(9)))

    pairs2 = []
    for f, g in [(high(f), high(g)) for f, g in pairs] + [
        (high(f) ^ maskk(32), high(g) ^ (mix(w) if w else 0)) for v, f, g, w in blocks
    ]:
        u = express(B, f)
        v = express(B, g)
        assert add(B, f & g, 1 << len(G))[0]
        G.append(f & g)
        pairs2.append([u, v])
    assert len(G) == 151 and rank(G + Gfull) == 151
    out = delta(5)
    wt = a["W"]
    terms = []
    for i in range(1, 95):
        f, g = tail[2 * i : 2 * i + 2]
        t = wt[i]
        terms.append((express(B, f), express(B, g), t))
        for j in ids(t):
            out[j] ^= f & g
    coeff = [express(B, t) for t in out]
    Path("extension.json").write_text(
        json.dumps(dict(pairs=pairs2, tail=terms, affine=coeff), indent=1)
    )
    print(
        "Validated high extension",
        len(pairs),
        "pure and",
        len(blocks),
        "mixed. 81 + 19 + 34 + 94 =",
        81 + 19 + 34 + 94,
    )


def run(program, args, name):
    with open(name + ".in") as fp, open(name + ".out", "w") as out:
        subprocess.run(["./" + program, *args], stdin=fp, stdout=out, check=True)


def main():
    p = Cond()
    linearize(p, 0, "spec.in")
    run("powers", ["1007", "47000"], "spec")
    a, b, c = map(int, Path("spec.out").read_text().splitlines()[0].split()[:3])
    A = decode(p, "spec.in", a ^ (b << 64) ^ (c << 90))
    Path("output0.json").write_text(json.dumps(dict(A=A, V=p.V, U=p.U, W=p.W)))
    with open("cw.in", "w") as f:
        for v in mat(p.W[29:], 30):
            print(v & ((1 << 64) - 1), v >> 64, file=f)
    run("cw", [], "cw")
    t = system()
    print(
        "Label variables, quadratic span, target rank",
        t["n"],
        rank(sum(t["Q"], [])),
        rank(t["dc"]),
    )
    spec(t, "fit")
    run("fit", ["2"], "fit")
    prog()


if __name__ == "__main__":
    main()
