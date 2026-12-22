"""CSIDH ideal action for general p = 3 mod 8; rectangle / lattice test for pairs of split primes l | p+1."""
import random, sys, itertools
from collections import Counter
from clgrp import compose, reduce, identity, forms, factorint
from search import struct_fast, order as form_order

def run(p, ells, seed=1):
    random.seed(seed)
    inv = lambda a: pow(a % p, p - 2, p)
    chi = lambda a: 0 if a % p == 0 else (1 if pow(a % p, (p - 1) // 2, p) == 1 else -1)
    rhs = lambda A, x: (x * x * x + A * x * x + x) % p
    def xDBL(P, a24):
        X, Z = P; t0 = (X + Z) ** 2 % p; t1 = (X - Z) ** 2 % p; t2 = (t0 - t1) % p
        return (t0 * t1 % p, t2 * (t1 + a24 * t2) % p)
    def xADD(P, Q, D):
        XP, ZP = P; XQ, ZQ = Q; XD, ZD = D
        u = (XP - ZP) * (XQ + ZQ) % p; v = (XP + ZP) * (XQ - ZQ) % p
        return (ZD * (u + v) ** 2 % p, XD * (u - v) ** 2 % p)
    def ladder(k, P, A):
        a24 = (A + 2) * inv(4) % p
        if k == 0: return (1, 0)
        R0, R1 = P, xDBL(P, a24)
        for b in bin(k)[3:]:
            if b == '1': R0, R1 = xADD(R0, R1, P), xDBL(R1, a24)
            else: R0, R1 = xDBL(R0, a24), xADD(R0, R1, P)
        return R0
    isinf = lambda P: P[1] % p == 0
    aff = lambda P: P[0] * inv(P[1]) % p

    # --- vertices: (p+1)P = O for random P on E and twist; then confirm with more points
    def is_ss(A, k):
        for _ in range(k):
            x = random.randrange(1, p)
            if rhs(A, x) == 0: continue
            if not isinf(ladder(p + 1, (x, 1), A)): return False
        return True
    verts = [A for A in range(p) if (A * A - 4) % p and is_ss(A, 2)]
    verts = [A for A in verts if is_ss(A, 30)]
    # independent check for small p: exact point count
    if p < 5000:
        exact = [A for A in range(p) if (A * A - 4) % p and
                 p + 1 + sum(chi(rhs(A, x)) for x in range(p)) == p + 1]
        assert exact == verts, "random-point vertex test disagrees with exact count"
    V = set(verts)

    def kernel_xs(A, l, twist):
        for _ in range(10000):
            x = random.randrange(1, p); c = chi(rhs(A, x))
            if c == 0 or (c == -1) != twist: continue
            Q = ladder((p + 1) // l, (x, 1), A)
            if isinf(Q): continue
            assert isinf(ladder(l, Q, A))
            a24 = (A + 2) * inv(4) % p
            pts = [Q]
            if l > 3: pts.append(xDBL(Q, a24))
            while len(pts) < (l - 1) // 2: pts.append(xADD(pts[-1], Q, pts[-2]))
            return [aff(P) for P in pts]
        raise RuntimeError
    def act1(A, l, tw=False):
        pi = 1; s = 0; st = 0
        for x in kernel_xs(A, l, tw):
            pi = pi * x % p; s = (s + x) % p; st = (st + inv(x)) % p
        return ((6 * st - 6 * s) + A) * pi * pi % p   # Costello-Hisil
    # tabulate permutations, with checks
    perm = {}
    for l in ells:
        for tw in (False, True):
            m = {}
            for A in verts:
                vals = {act1(A, l, tw) for _ in range(3)}
                assert len(vals) == 1, ("action not well defined", A, l)
                B = vals.pop(); assert B in V, ("image not supersingular", A, l)
                m[A] = B
            assert len(set(m.values())) == len(verts), "not a permutation"
            perm[(l, tw)] = m
        assert all(perm[(l, True)][perm[(l, False)][A]] == A for A in verts), "l lbar != id"
    return verts, perm

def orbit_len(m, A):
    n, B = 1, m[A]
    while B != A: B = m[B]; n += 1
    return n

def analyze(p, ells):
    D = -4 * p
    h, invf = struct_fast(D)
    verts, perm = run(p, ells)
    print(f"\n=== p = {p}  (p+1 = {factorint(p+1)})  cl(-4p) = {invf}, h = {h}, vertices = {len(verts)}")
    assert len(verts) == h
    e = identity(D); fac = factorint(h)
    P = {l: perm[(l, False)] for l in ells}
    ordA = {}
    for l in ells:
        lens = Counter(orbit_len(P[l], A) for A in verts)
        # order of the prime form (l, b, *) in the form class group
        b = next(b for b in range(l) if (b * b - D) % (4 * l) == 0 and b % 2 == D % 2) if l > 2 else None
        b = next(b for b in range(-l + 1, l + 1) if (b * b - D) % (4 * l) == 0)
        f = reduce((l, b, (b * b - D) // (4 * l)))
        of = form_order(f, h, fac, D, e)
        ordA[l] = list(lens)[0]
        print(f"  l={l}: action orbit lengths {dict(lens)} ; order of prime form in cl = {of}  -> {'OK' if lens == Counter({of: h}) and len(lens)==1 or set(lens)=={of} else 'MISMATCH'}")
    for l1, l2 in itertools.combinations(ells, 2):
        closed = sum(P[l2][P[l1][A]] == P[l1][P[l2][A]] for A in verts)
        # also with conjugates
        closed_c = sum(perm[(l2, True)][P[l1][A]] == P[l1][perm[(l2, True)][A]] for A in verts)
        A0 = verts[0]
        # subgroup <l1>: orbit of A0; intersection <l1> ∩ <l2>: smallest k>0 with l2^k A0 in l1-orbit
        orb1 = [A0]; B = P[l1][A0]
        while B != A0: orb1.append(B); B = P[l1][B]
        S1 = set(orb1)
        k, B = 1, P[l2][A0]
        while B not in S1: B = P[l2][B]; k += 1
        n1, n2 = len(orb1), ordA[l2]
        inter = n2 // k  # |<l1> ∩ <l2>|
        j = orb1.index(B)
        # reachable set under <l1,l2>
        seen = {A0}; st = [A0]
        while st:
            C = st.pop()
            for m in (P[l1], P[l2]):
                if m[C] not in seen: seen.add(m[C]); st.append(m[C])
        # lattice coordinates: is (i,j) -> l1^i l2^j A0 a bijection Z/n1 x Z/n2 -> verts?
        img = {}
        C = A0
        for jj in range(n2):
            Dd = C
            for ii in range(n1):
                img[(ii, jj)] = Dd; Dd = P[l1][Dd]
            C = P[l2][C]
        bij = len(set(img.values())) == n1 * n2 == len(verts)
        rel = f"l{l2}^{k} = l{l1}^{j}" 
        # check the relation holds at every vertex
        def pw(m, A, t):
            for _ in range(t): A = m[A]
            return A
        relall = all(pw(P[l2], A, k) == pw(P[l1], A, j) for A in verts)
        print(f"  pair ({l1},{l2}): rectangle closes at {closed}/{len(verts)} (with l{l2}-bar: {closed_c}/{len(verts)}); "
              f"orbit lengths {n1}x{n2}={n1*n2}; |<l{l1}> ∩ <l{l2}>| = {inter}; first relation {rel} (holds everywhere: {relall}); "
              f"reachable from one vertex {len(seen)}/{len(verts)}; (i,j)->l1^i l2^j A0 bijective onto all vertices: {bij}")

if __name__ == '__main__':
    p = int(sys.argv[1]); ells = [int(x) for x in sys.argv[2:]]
    analyze(p, ells)

def form_inter(p, l1, l2):
    """|<f_l1> ∩ <f_l2>| computed purely with forms (independent of the isogeny code)."""
    D = -4 * p
    def pf(l):
        b = next(b for b in range(-l + 1, l + 1) if (b * b - D) % (4 * l) == 0)
        return reduce((l, b, (b * b - D) // (4 * l)))
    e = identity(D)
    f1, f2 = pf(l1), pf(l2)
    S = [e]; g = compose(e, f1, D)
    while g != e: S.append(g); g = compose(g, f1, D)
    S = set(S)
    k, g = 1, f2
    while g not in S: g = compose(g, f2, D); k += 1
    n2, g = 1, f2
    while g != e: g = compose(g, f2, D); n2 += 1
    return n2 // k
