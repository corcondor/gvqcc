"""Tests the formulas EXACTLY as written in the report (1-based local indices),
independently of lean_mirror.py: F1, F3, F4(a-d), F5, old-state erasure,
folded apply, 5-product merge.  GF(4096), real weights (evaluated at random
points) and random weights, with forced zeros.
"""
import random

from gf import W, mul, inv, peval

rng = random.Random(90210)


def det(M):
    M = [r[:] for r in M]
    n, d = len(M), 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None:
            return 0
        M[c], M[piv] = M[piv], M[c]
        d = mul(d, M[c][c])
        iv = inv(M[c][c])
        for r in range(c + 1, n):
            f = mul(M[r][c], iv)
            if f:
                M[r] = [x ^ mul(f, y) for x, y in zip(M[r], M[c])]
    return d


def prod(xs):
    out = 1
    for x in xs:
        out = mul(out, x)
    return out


def K(a, w, i, j):
    """K(i..j), 1-based; K(i..i-1)=1, K(i..i-2)=0."""
    if j == i - 2:
        return 0
    k0, k1 = 1, 0
    for t in range(i, j + 1):
        k0, k1 = mul(a[t], k0) ^ mul(w[t], k1), k0
    return k0


def F3(a, w, k):
    h, m = k // 2, (k + 1) // 2
    S = [[0] * (m + 1) for _ in range(m + 1)]
    for r in range(1, h + 1):
        for c in range(1, h + 1):
            v = 0
            if c == r:
                v ^= w[2 * r]
            if c == r - 1:
                v ^= 1
            if c >= r:
                v ^= mul(mul(a[2 * r - 1], prod(w[2 * t + 1] for t in range(r, c))), a[2 * c])
            S[r][c] = v
    if k % 2 == 1:
        for r in range(1, h + 1):
            S[r][m] = mul(a[2 * r - 1], prod(w[2 * t + 1] for t in range(r, h + 1)))
        if h >= 1:
            S[m][h] = 1
        S[m][m] = a[k]
    return det([row[1:] for row in S[1:]]), m


def F4(a, w, k, unpaired_first):
    """local stages 1..k; pairs are consecutive stages after the optional
    unpaired first stage.  returns (value, order, case)."""
    start = 2 if unpaired_first else 1
    rest = k - start + 1
    m = rest // 2
    tail = rest % 2 == 1
    c = [None, 1]
    v, beta, wp = [None], [None], [None]
    for i in range(1, m + 1):
        first = start + 2 * (i - 1)
        lam = mul(w[first + 1], inv(w[first]))
        c.append(mul(c[i], lam))
        v.append(mul(c[i], a[first]))
        beta.append(mul(a[first + 1], inv(c[i + 1])))
        wp.append(w[first])
    sig = [0] * (m + 2)
    for i in range(m, 0, -1):
        sig[i] = sig[i + 1] ^ beta[i]
    M = [[(wp[i] if i == j else 0) ^ mul(sig[max(i, j)], v[j]) for j in range(1, m + 1)]
         for i in range(1, m + 1)]
    cend = c[m + 1]
    if not unpaired_first and not tail:                         # (a)
        return mul(cend, det(M) if m else 1), m, "a"
    if unpaired_first and not tail:                             # (b)
        a0 = a[1]
        G = [[a0 ^ sig[1]] + [mul(sig[j], v[j]) for j in range(1, m + 1)]]
        G += [[sig[i]] + M[i - 1] for i in range(1, m + 1)]
        return mul(cend, det(G)), len(G), "b"
    al, wl = a[k], w[k]
    if not unpaired_first:                                      # (c)
        G = [M[i] + [wl] for i in range(m)] + [[v[j] for j in range(1, m + 1)] + [mul(cend, al)]]
        return det(G), len(G), "c"
    a0 = a[1]                                                   # (d)
    G = [[a0 ^ sig[1]] + [mul(sig[j], v[j]) for j in range(1, m + 1)] + [wl]]
    G += [[sig[i]] + M[i - 1] + [wl] for i in range(1, m + 1)]
    G += [[1] + [v[j] for j in range(1, m + 1)] + [mul(cend, al)]]
    return det(G), len(G), "d"


def F5(a, w, k, unpaired_first, p, q):
    D, E = p, q
    j = 1
    if unpaired_first:                   # plain stage
        D, E = mul(a[1], D) ^ mul(w[1], E), D
        j = 2
    c = 1
    while j + 1 <= k:
        lam = mul(w[j + 1], inv(w[j]))
        cn = mul(c, lam)
        v, beta = mul(c, a[j]), mul(a[j + 1], inv(cn))
        E = mul(w[j], E) ^ mul(v, D)
        D = mul(w[j], D) ^ mul(beta, E)
        c = cn
        j += 2
    Pe, Pe1 = mul(c, D), E
    if j == k:                           # trailing plain stage
        Pe, Pe1 = mul(a[k], Pe) ^ mul(w[k], Pe1), Pe
    return Pe, Pe1


def rnd(mode):
    if mode == 1:
        return 0
    if mode == 2:
        return rng.choice([0, 0, 1])
    if mode == 3:
        return rng.choice([0, rng.randrange(4096)])
    return rng.randrange(4096)


def one(a, w, k, p, q, pairs_ok, unpaired_first, tally):
    # plain recurrence on local stages 1..k
    P, Q = p, q
    for t in range(1, k + 1):
        P, Q = mul(a[t], P) ^ mul(w[t], Q), P
    A, B = K(a, w, 1, k), K(a, w, 2, k)
    C, D = K(a, w, 1, k - 1), K(a, w, 2, k - 1)
    qq = mul(w[1], q)
    assert P == mul(A, p) ^ mul(B, qq), "F1 first"
    assert Q == mul(C, p) ^ mul(D, qq), "F1 second"
    Delta = prod(w[t] for t in range(1, k + 1))
    assert mul(A, mul(w[1], D)) ^ mul(mul(w[1], B), C) == Delta, "det"
    val, order = F3(a, w, k)
    assert val == A and order == (k + 1) // 2, ("F3", k)
    tally["F1"] += 1
    tally["F3"] += 1
    # folded apply
    assert P == mul(A ^ qq, B ^ p) ^ mul(A, B) ^ mul(p, qq), "folded 1"
    assert Q == mul(C ^ qq, D ^ p) ^ mul(C, D) ^ mul(p, qq), "folded 2"
    tally["folded"] += 1
    # old-state recovery
    d1 = prod(w[t] for t in range(2, k + 1))
    assert mul(mul(D, P) ^ mul(B, Q), inv(d1)) == p, "erase p"
    assert mul(mul(C, P) ^ mul(A, Q), inv(Delta)) == q, "erase q"
    tally["erase"] += 1
    if pairs_ok:
        val, order, case = F4(a, w, k, unpaired_first)
        assert val == A, ("F4", case, k)
        assert F5(a, w, k, unpaired_first, p, q) == (P, Q), ("F5", k)
        tally["F4" + case] += 1
        tally["F5"] += 1


def merge5(tally):
    h11, h12, h21, h22, g11, g12, g21, g22 = (rnd(rng.randrange(5) if rng.random() < .5 else 0)
                                              for _ in range(8))
    dH = mul(h11, h22) ^ mul(h12, h21)
    dG = mul(g11, g22) ^ mul(g12, g21)
    m1 = mul(h11, g11)
    m2 = mul(h12, g21)
    m3 = mul(h22 ^ g12, h11 ^ h21 ^ g21 ^ g22)
    m4 = mul(h12 ^ h22 ^ g11 ^ g12, h21 ^ g22)
    m5 = mul(h12 ^ h22 ^ g12, h21 ^ g21 ^ g22)
    assert m1 ^ m2 == mul(h11, g11) ^ mul(h12, g21)
    assert m2 ^ m3 ^ m5 ^ dH == mul(h11, g12) ^ mul(h12, g22)
    assert m2 ^ m4 ^ m5 ^ dG == mul(h21, g11) ^ mul(h22, g21)
    tally["merge5"] += 1


def main():
    tally = {key: 0 for key in ("F1", "F3", "folded", "erase", "F4a", "F4b", "F4c", "F4d", "F5", "merge5")}
    # real weights: every window; pairs are (2i, 2i+1)
    for s in range(1, 28):
        for e in range(s, 28):
            k = e - s + 1
            for trial in range(25):
                mode = trial % 5
                x = rng.randrange(4096)
                a = [None] + [rnd(mode) for _ in range(k)]
                w = [None] + [peval(W[j], x) for j in range(s, e + 1)]
                assert all(w[1:])
                one(a, w, k, rnd(mode if trial % 2 else 0), rnd(mode if trial % 3 else 0),
                    True, s % 2 == 1, tally)
    real = tally["F1"]
    # random weights: pairs proportional by construction
    for trial in range(30000):
        k = 1 + trial % 14
        mode = (trial // 14) % 5
        unpaired_first = rng.random() < .5
        a = [None] + [rnd(mode) for _ in range(k)]
        w = [None] * (k + 1)
        t = 1
        if unpaired_first:
            w[1] = rng.randrange(1, 4096)
            t = 2
        while t <= k:
            w[t] = rng.randrange(1, 4096)
            if t + 1 <= k:
                w[t + 1] = mul(w[t], rng.randrange(1, 4096))
            t += 2
        one(a, w, k, rnd(mode), rnd(mode), True, unpaired_first, tally)
    for _ in range(20000):
        merge5(tally)
    print("real-weight trials: %d (378 windows x 25); random-weight trials: %d" % (real, tally["F1"] - real))
    print("passed:", tally)
    print("ALL PASS")


if __name__ == "__main__":
    main()
