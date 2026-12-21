"""Finite checks for Bank 2, W31 fixed. Requires Python >=3.10."""
from collections import Counter
from functools import reduce
from operator import xor
import itertools, json, math
from pathlib import Path

sample = json.loads(Path(__file__).with_name("parameter2.json").read_text())
C = (1 << 76) - 1
W, H, g, h = (sample[j] for j in ["W", "H", "g", "h"])
Q, M, S = (sample[j] for j in ["Q", "M", "S"])
Y, I = sample["targets"], sample["I"]
DB = C << 77


def bits(t):
    while t:
        j = t & -t
        yield j.bit_length() - 1
        t ^= j


def dot(x, y):
    return (x & y).bit_count() & 1


def apply(X, m):
    return reduce(xor, (X[j] for j in bits(m)), 0)


def reduce_row(B, t, w=0):
    while t and (j := t.bit_length()-1) in B:
        z, v = B[j]
        t ^= z
        w ^= v
    return t, w


def span(X):
    B, K = {}, []
    for i, x in enumerate(X):
        u, v = reduce_row(B, x, 1 << i)
        if u:
            B[u.bit_length()-1] = (u, v)
        else:
            K.append(v)
    return B, K


def basis(X):
    return span(X)[0]


def null(X):
    return span(X)[1]


def coef(B, x):
    u, v = reduce_row(B, x)
    assert u == 0
    return v


def vals(X):
    return (apply(X, m) for m in range(1 << len(X)))


def row(X, y):
    return sum(((z >> y) & 1) << j for j, z in enumerate(X))


def transpose(X, n):
    return [row(X, j) for j in range(n)]


def result(y, l):
    """Evaluate all 24 mixed gates and all 121 remaining paid outputs at one cell."""
    base = row(sample["g0"], y)
    t = base ^ (l << 15)
    q = sample["loss"][y]
    for j in bits(l << 15):
        assert j >= 35
        q ^= S[j-17]
    for j in [*range(50, 74), *sample["tail"]]:
        a, b = M[j]
        z = dot(t, a) & dot(t, b)
        if j < 74:
            t ^= (z ^ (t >> (j+17) & 1)) << (j+17)
        if z ^ (dot(base, a) & dot(base, b)):
            q ^= S[j]
    return coef(basis(Q), q)


B = basis(H)
assert len(B) == 52 and len(basis(W)) == 31 and len(basis(Q)) == 2
assert not reduce_row(basis(W), g)[0] and not reduce_row(basis(W), h)[0]
wv = [coef(B, t) for t in W]
for y, table in enumerate(sample["labels"]):
    assert len(table) == len(set(table)) and 0 not in table
    for l in table:
        assert 0 < l < (1 << 52)
        result(y, l)
available = [[l for l in table if not any(dot(z, l) for z in wv)] for table in sample["labels"]]
options = [[l for l in table if dot(l, coef(B, g & h)) == (g >> y & 1)]
           for y, table in enumerate(available)]
free = [j for j in range(76) if j not in I]
baseline = [0 if j in I else result(j, 0) for j in range(76)]
mask0, mask1 = transpose(baseline, 2)
inactive = [y for y in Y if not (g >> y & 1)]


def first_activation():
    # s,t may each depend on g and h only through the fixed W31 table.
    absent = sum(1 << j for j in range(76) if not available[j])
    K = null([v & absent for v in W + [mask0, mask1]])
    values = [{l: result(j, l) for l in table} for j, table in enumerate(available)]
    attempts = Counter()
    accepted = set()
    for m in vals(K):
        eta = m >> len(W)
        v = apply(W, m & ((1 << len(W)) - 1))
        if not v:
            continue
        for w in vals(null([v & u for u in W] + H)):
            u = apply(W, w & ((1 << len(W))-1))
            if u & v in (0, v):
                continue
            t = coef(B, u & v)
            count = 0
            for y in I + free:
                diff = v >> y & 1
                if y not in I and dot(eta, baseline[y]) == diff:
                    continue
                if not any(dot(t, l) ^ dot(eta, a) == diff for l, a in values[y].items()):
                    break
                count += 1
            else:
                accepted.add((eta, v, min((u & v), (u & v) ^ v)))
            if eta:
                attempts[count] += 1
    assert accepted == {(0, g, min(g & h, (g & h) ^ g))}
    return dict(classes=len(accepted), nonzero_Q_trials=sum(attempts.values()),
                nonzero_Q_best_prefix=max(attempts), nonzero_Q_valid=sum(eta != 0 for eta, *_ in accepted))


def expanded(L):
    def ext(u):
        v = coef(B, u)
        return u ^ (((u & C) ^ sum(dot(v, l) << y for y, l in L.items())) << 77)
    X = list(map(ext, H))
    Z = [v << 77 for v in transpose([result(y, L.get(y, 0)) for y in range(76)], 2)]
    K = [apply(X, v) for v in null(transpose([L[j] for j in inactive], 52))]
    return X, Z, K


def later_activation(X, Z, K):
    out = C ^ sum(1 << y for y in Y)
    T = X + Z + [DB]
    A = basis(K + [DB])
    kk = null([v & out for v in K] + [q >> 77 & out for q in Z])
    for m in vals(kk):
        v = apply(K, m & ((1 << len(K))-1))
        if not v:
            continue
        P, N = span(T + [v & x for x in K])
        res, d = reduce_row(P, DB & v)
        if res:
            continue
        # This family is affine. Membership in A can be checked on one
        # representative and its translates by the generators of the kernel.
        for h0 in [0, *N]:
            u = DB ^ apply(K, (d ^ h0) >> len(T))
            if reduce_row(A, u & v)[0]:
                return 1
    return 0


def mixed_activation(X, Z, K):
    """Ordinary 77 cells followed by the a,b,c rows, each 76 cells."""
    def hi(u):
        v = u & ((1 << 77) - 1)
        return v ^ ((v & C) << 77) ^ ((u >> 77) << 153) ^ ((v & C) << 229)
    def ac(z):
        f = z & C
        return (f ^ (z >> 77 & C)) ^ ((f ^ (z >> 229 & C)) << 76)
    words = sample["low"][:]
    for j, u in zip(sample["ID"], X):
        words[j] = hi(u)
    for j in range(50, 74):
        r, s = M[j]
        words[j+17] = apply(words, r) & apply(words, s)
    words[92] = words[93] = 0
    a, b, c = C << 77, C << 153, C << 229
    G = list(map(hi, K))
    T = list(map(hi, X + Z)) + words[67:] + [a, b, c]
    for j in sample["pure"]:
        r, s = M[j]
        T.append(apply(words, r) & apply(words, s))
    A = basis(G + [a, b, c])
    T0 = [x for x, _ in basis(map(ac, T)).values()]
    # A rank-one pair of offsets can be brought to (0,d) by GL(2).
    for side in [a, c, a ^ c]:
        for t in vals(null(T0 + [ac(side & x) for x in G])):
            z = apply(G, t >> len(T0))
            for f in [z, z ^ b]:
                P, N = span(T + [f & x for x in G + [b]])
                r, v = reduce_row(P, f & side)
                if r:
                    continue
                for h0 in [0, *N]:
                    z0 = side ^ apply(G + [b], (v ^ h0) >> len(T))
                    if reduce_row(A, f & z0)[0]:
                        return 1
    D = [ac(a & x) for x in G] + [ac(c & x) for x in G]
    target = basis(T)
    for k in vals(null(T0 + D)):
        u = apply(G, (k >> len(T0)) & ((1 << len(G))-1)) ^ c
        v = apply(G, k >> (len(T0) + len(G))) ^ a
        for f in [u, u ^ b]:
            for j in [v, v ^ b]:
                if reduce_row(A, f & j)[0] and not reduce_row(target, f & j)[0]:
                    return 1
    return 0


def check():
    summary = dict(parent_sha256=sample["parent"], supplied_labels=sum(map(len, sample["labels"])),
                   fixed_kernel=31, inactive=inactive, candidates=math.prod(len(options[y]) for y in Y),
                   first=first_activation(), plain_success=0, ac_success=0)
    for labels in itertools.product(*(options[y] for y in Y)):
        X, Z, K = expanded(dict(zip(Y, labels)))
        assert len(K) == 47
        summary["plain_success"] += later_activation(X, Z, K)
        summary["ac_success"] += mixed_activation(X, Z, K)
    assert summary["candidates"] == 16 and not summary["plain_success"] and not summary["ac_success"]
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(check(), indent=2))
