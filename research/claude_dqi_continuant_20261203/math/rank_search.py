"""Exact minimum number of products (GF(2)-coefficient algorithms) for the
small maps that appear when two window transfers are merged at one
evaluation point:  C = H * G  (2x2), with some entries of H, G public.

(a) bilinear algorithms (factor1 linear in H, factor2 linear in G): exact
    tensor rank over GF(2).
(b) commutative algorithms (both factors arbitrary linear forms in all of
    H, G; squares are free in char 2) modulo the public determinants
    det H, det G: exact minimum over GF(2)-coefficient algorithms.
"""
import itertools
import sys

import numpy as np


def span_basis(vecs):
    basis = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                break
    return basis


def reduce(v, basis):
    while v:
        h = v.bit_length() - 1
        if h in basis:
            v ^= basis[h]
        else:
            return v
    return 0


def full_reduce(v, basis):
    """canonical representative of v modulo span(basis)."""
    for h in sorted(basis, reverse=True):
        if v >> h & 1:
            v ^= basis[h]
    return v


def contains(vecs, targets):
    b = span_basis(vecs)
    return all(reduce(t, b) == 0 for t in targets)


# ---------------- (a) bilinear rank ----------------
def bilinear_rank(hdata, gdata, outs):
    """hdata/gdata: sets of (i,l)/(l,j) that are data; outs: set of (i,j)."""
    hs = sorted(hdata)
    gs = sorted(gdata)
    idx = {(a, b): a * len(gs) + b for a in range(len(hs)) for b in range(len(gs))}
    targets = []
    for (i, j) in outs:
        t = 0
        for l in range(2):
            if (i, l) in hdata and (l, j) in gdata:
                t ^= 1 << idx[(hs.index((i, l)), gs.index((l, j)))]
        if t:
            targets.append(t)
    if not targets:
        return 0
    ones = []
    for u in range(1, 1 << len(hs)):
        for v in range(1, 1 << len(gs)):
            f = 0
            for a in range(len(hs)):
                if u >> a & 1:
                    f |= v << (a * len(gs))
            ones.append(f)
    oneset = set(ones)
    tb = span_basis(targets)
    t = len(tb)
    r = t
    while True:
        extra = r - t
        found = False
        for comb in itertools.combinations(ones, extra):
            vb = span_basis(list(tb.values()) + list(comb))
            if len(vb) != r:
                continue
            elems = [0]
            for g in vb.values():
                elems += [e ^ g for e in elems]
            inside = [e for e in elems if e in oneset]
            if contains(inside, targets):
                found = True
                break
        if found:
            return r
        r += 1
        if r - t > 3:
            return None  # not needed for these sizes


# ---------------- (b) commutative, modulo determinants ----------------
def comm_min(nvars, targets, D, rmax):
    """smallest r<=rmax such that r decomposable 2-forms u^v together with
    span(D) contain all targets.  Exhaustive when rmax - dim(T+D)+len(D) <= 2.
    Returns (r_found_or_None, exhaustive_flag)."""
    pairs = list(itertools.combinations(range(nvars), 2))
    pidx = {p: n for n, p in enumerate(pairs)}

    def wedge(u, v):
        f = 0
        for (i, j), n in pidx.items():
            if ((u >> i & 1) & (v >> j & 1)) ^ ((u >> j & 1) & (v >> i & 1)):
                f |= 1 << n
        return f

    dec = set()
    for u in range(1, 1 << nvars):
        for v in range(u + 1, 1 << nvars):
            dec.add(wedge(u, v))
    dec.discard(0)
    dec = sorted(dec)
    Db = span_basis(D)
    Ub = span_basis(list(D) + list(targets))
    dimU, dimD = len(Ub), len(Db)
    # classes of decomposables modulo U
    cls = {}
    for d in dec:
        cls.setdefault(full_reduce(d, Ub), []).append(d)
    keys = sorted(k for k in cls if k)
    zero = cls.get(0, [])

    def ok(members, r):
        """members: decomposables allowed; need <= r of them + D covering T."""
        if not contains(members + list(Db.values()), targets):
            return False
        # greedy basis of members modulo D, then check size; try all subsets
        mb = {}
        chosen = []
        for m in members:
            x = full_reduce(m, Db)
            x = reduce(x, mb)
            if x:
                mb[x.bit_length() - 1] = x
                chosen.append(m)
        if len(chosen) <= r:
            return True
        for sub in itertools.combinations(members, r):
            if contains(list(sub) + list(Db.values()), targets):
                return True
        return False

    results = {}
    for r in range(len(targets), rmax + 1):
        extra = r + dimD - dimU      # dim of (span(V)+D) beyond U
        if extra < 0:
            continue
        if extra > 2:
            return None, False
        if ok(zero, r):
            return r, True
        if extra >= 1:
            for k1 in keys:
                if ok(zero + cls[k1], r):
                    return r, True
        if extra >= 2:
            maxbit = (1 << len(pairs))
            table = np.zeros(maxbit, dtype=np.int32) if len(pairs) <= 24 else None
            karr = np.array(keys, dtype=np.int64)
            cnt = np.array([len(cls[k]) for k in keys], dtype=np.int32)
            need = len(span_basis([full_reduce(t, Db) for t in targets]))
            if table is not None:
                table[karr] = cnt
                lookup = lambda a: table[a]
            else:
                def lookup(a):
                    pos = np.searchsorted(karr, a)
                    pos[pos >= len(karr)] = 0
                    return np.where(karr[pos] == a, cnt[pos], 0)
            nz = len(zero)
            for n1, k1 in enumerate(keys):
                rest = karr[n1 + 1:]
                if not len(rest):
                    break
                third = rest ^ k1
                total = nz + cnt[n1] + cnt[n1 + 1:] + lookup(third)
                for off in np.nonzero(total >= need)[0]:
                    k2 = int(rest[off])
                    k3 = k1 ^ k2
                    if k3 < k1:
                        continue
                    members = zero + cls[k1] + cls[k2] + cls.get(k3, [])
                    if ok(members, r):
                        return r, True
    return None, True


def forms():
    # variables: h11 h12 h21 h22 (0..3), g11 g12 g21 g22 (4..7)
    nv = 8
    pairs = list(itertools.combinations(range(nv), 2))
    bit = lambda i, j: 1 << pairs.index((min(i, j), max(i, j)))
    h = lambda i, j: 2 * i + j
    g = lambda i, j: 4 + 2 * i + j
    outs = {(i, j): bit(h(i, 0), g(0, j)) ^ bit(h(i, 1), g(1, j)) for i in range(2) for j in range(2)}
    detH = bit(h(0, 0), h(1, 1)) ^ bit(h(0, 1), h(1, 0))
    detG = bit(g(0, 0), g(1, 1)) ^ bit(g(0, 1), g(1, 0))
    return nv, outs, detH, detG


if __name__ == "__main__":
    full = {(i, j) for i in range(2) for j in range(2)}
    pat = {1: {(0, 0)}, 2: {(0, 0), (0, 1), (1, 0)}, 3: full}
    print("(a) bilinear tensor ranks; pattern 1 = single stage, 2 = two stages, 3 = >=3 stages")
    names = {(0, 0): "11", (0, 1): "12", (1, 0): "21", (1, 1): "22"}
    for ph in (1, 2, 3):
        for pg in (1, 2, 3):
            row = []
            for n in range(1, 5):
                for S in itertools.combinations(sorted(full), n):
                    row.append(("+".join(names[o] for o in S), bilinear_rank(pat[ph], pat[pg], set(S))))
            print("H", ph, "G", pg, dict(row))
            sys.stdout.flush()
    nv, outs, dH, dG = forms()
    print("(b) commutative algorithms, all entries data")
    for S in [[(0, 0), (0, 1), (1, 0), (1, 1)], [(0, 0), (0, 1), (1, 0)], [(0, 0), (0, 1)], [(0, 0)]]:
        T = [outs[o] for o in S]
        base = bilinear_rank(full, full, set(S))
        for label, D in (("no det", []), ("mod det H,det G", [dH, dG])):
            res = comm_min(nv, T, D, base - 1)
            print("outputs", [names[o] for o in S], label, ": bilinear rank", base,
                  "| algorithm with", base - 1, "or fewer products:",
                  ("found %d" % res[0]) if res[0] is not None else ("none (exhaustive)" if res[1] else "not searched"))
            sys.stdout.flush()
    # matrix-vector apply modulo det H : variables h11 h12 h21 h22 p q
    nv = 6
    pairs = list(itertools.combinations(range(nv), 2))
    bit = lambda i, j: 1 << pairs.index((min(i, j), max(i, j)))
    T = [bit(0, 4) ^ bit(1, 5), bit(2, 4) ^ bit(3, 5)]
    detH = bit(0, 3) ^ bit(1, 2)
    for D, label in (([], "no det"), ([detH], "mod det H")):
        res = comm_min(nv, T, D, 3)
        print("matrix-vector 2x2 apply", label, ": algorithm with <=3 products:",
              ("found %d" % res[0]) if res[0] is not None else ("none (exhaustive)" if res[1] else "not searched"))
