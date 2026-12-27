"""For every block-length pattern (1, 2, >=3) of the two operands and every set
of needed outputs, find the smallest number of products when the public
determinants may be used (commutative algorithms, GF(2) coefficients, squares
free), and extract an explicit algorithm:

    C_o = sum_{r in R_o} L_r * M_r  + (free terms)

The free terms are GF(2)-linear (including squares) and public constants.
"""
import itertools
import sys

import numpy as np

from rank_search import span_basis, reduce, full_reduce, contains, bilinear_rank

FULL = {(0, 0), (0, 1), (1, 0), (1, 1)}
PAT = {1: {(0, 0)}, 2: {(0, 0), (0, 1), (1, 0)}, 3: FULL}
NAMES = {(0, 0): "11", (0, 1): "12", (1, 0): "21", (1, 1): "22"}


def setup(ph, pg):
    hs = sorted(PAT[ph])
    gs = sorted(PAT[pg])
    var = {("h",) + e: n for n, e in enumerate(hs)}
    var.update({("g",) + e: len(hs) + n for n, e in enumerate(gs)})
    nv = len(var)
    pairs = list(itertools.combinations(range(nv), 2))
    pidx = {p: n for n, p in enumerate(pairs)}

    def bit(a, b):
        return 1 << pidx[(min(a, b), max(a, b))]

    def target(i, j):
        t = 0
        for l in range(2):
            a, b = ("h", i, l), ("g", l, j)
            if a in var and b in var:
                t ^= bit(var[a], var[b])
        return t

    D = []
    for side, p in (("h", ph), ("g", pg)):
        if p >= 2:                       # det relation involves data
            q = 0
            if (side, 0, 0) in var and (side, 1, 1) in var:
                q ^= bit(var[(side, 0, 0)], var[(side, 1, 1)])
            q ^= bit(var[(side, 0, 1)], var[(side, 1, 0)])
            D.append(q)
    return var, nv, pairs, pidx, bit, target, D


def wedge_table(nv, pairs):
    dec = {}
    for u in range(1, 1 << nv):
        for v in range(u + 1, 1 << nv):
            f = 0
            for n, (i, j) in enumerate(pairs):
                if ((u >> i & 1) & (v >> j & 1)) ^ ((u >> j & 1) & (v >> i & 1)):
                    f |= 1 << n
            if f and f not in dec:
                dec[f] = (u, v)
    return dec


def search(dec, targets, D, npairs, r):
    """find <= r decomposables with span(+D) containing targets; return list or
    None; second value False if the search was not exhaustive."""
    Db = span_basis(D)
    Ub = span_basis(list(D) + list(targets))
    extra = r + len(Db) - len(Ub)
    if extra < 0:
        return None, True
    if extra > 2:
        return None, False
    cls = {}
    for d in dec:
        cls.setdefault(full_reduce(d, Ub), []).append(d)
    keys = sorted(k for k in cls if k)
    zero = cls.get(0, [])
    need = len(span_basis([full_reduce(t, Db) for t in targets]))

    def pick(members):
        if not contains(members + list(Db.values()), targets):
            return None
        mb, chosen = {}, []
        for m in members:
            x = reduce(full_reduce(m, Db), mb)
            if x:
                mb[x.bit_length() - 1] = x
                chosen.append(m)
        if len(chosen) <= r:
            return chosen
        for sub in itertools.combinations(members, r):
            if contains(list(sub) + list(Db.values()), targets):
                return list(sub)
        return None

    got = pick(zero)
    if got is not None:
        return got, True
    if extra >= 1:
        for k1 in keys:
            got = pick(zero + cls[k1])
            if got is not None:
                return got, True
    if extra >= 2 and keys:
        karr = np.array(keys, dtype=np.int64)
        cnt = np.array([len(cls[k]) for k in keys], dtype=np.int32)
        table = np.zeros(1 << npairs, dtype=np.int32) if npairs <= 24 else None
        if table is not None:
            table[karr] = cnt

        def lookup(a):
            if table is not None:
                return table[a]
            pos = np.searchsorted(karr, a)
            pos[pos >= len(karr)] = 0
            return np.where(karr[pos] == a, cnt[pos], 0)

        nz = len(zero)
        for n1, k1 in enumerate(keys):
            rest = karr[n1 + 1:]
            if not len(rest):
                break
            total = nz + cnt[n1] + cnt[n1 + 1:] + lookup(rest ^ k1)
            for off in np.nonzero(total >= need)[0]:
                k2 = int(rest[off])
                k3 = k1 ^ k2
                if k3 < k1:
                    continue
                got = pick(zero + cls[k1] + cls[k2] + cls.get(k3, []))
                if got is not None:
                    return got, True
    return None, True


def express(chosen, D, target):
    """target = sum(chosen subset) + sum(D subset); return the index sets."""
    gens = list(chosen) + list(D)
    basis = {}                         # lead -> (vector, mask of generators)
    for n, g in enumerate(gens):
        v, m = g, 1 << n
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h][0]
                m ^= basis[h][1]
            else:
                basis[h] = (v, m)
                break
    v, m = target, 0
    while v:
        h = v.bit_length() - 1
        v ^= basis[h][0]
        m ^= basis[h][1]
    use = [n for n in range(len(chosen)) if m >> n & 1]
    used_d = [n - len(chosen) for n in range(len(chosen), len(gens)) if m >> n & 1]
    return use, used_d


def best_algorithm(ph, pg, S, verbose=False):
    """returns dict(cost, factors, expr, dets, exhaustive_below)."""
    var, nv, pairs, pidx, bit, target, D = setup(ph, pg)
    targets = [target(i, j) for (i, j) in S]
    nz = [t for t in targets if t]
    base = bilinear_rank(PAT[ph], PAT[pg], set(S))
    dec = wedge_table(nv, pairs)
    best = None
    r = base - 1                      # the bilinear algorithm (base) is known
    lower_exhaustive = False
    # look for something strictly better than bilinear, then keep going down
    while r >= 0:
        if not nz:
            best = []
            lower_exhaustive = True
            break
        got, exh = search(list(dec), nz, D, len(pairs), r)
        if got is None:
            lower_exhaustive = exh
            break
        best = got
        r = len(got) - 1
    if best is None:
        return dict(cost=base, base=base, factors=None, exhaustive=lower_exhaustive)
    factors = [dec[d] for d in best]
    expr = {}
    for o, t in zip(S, targets):
        expr[o] = express(best, D, t) if t else ([], [])
    return dict(cost=len(best), base=base, factors=factors, expr=expr, var=var,
                exhaustive=lower_exhaustive)


if __name__ == "__main__":
    for ph in (1, 2, 3):
        for pg in (1, 2, 3):
            out = []
            for n in range(1, 5):
                for S in itertools.combinations(sorted(FULL), n):
                    res = best_algorithm(ph, pg, S)
                    tag = "" if res["exhaustive"] else "(<=)"
                    gain = "" if res["cost"] == res["base"] else " [bilinear %d]" % res["base"]
                    out.append("%s:%d%s%s" % ("+".join(NAMES[o] for o in S), res["cost"], tag, gain))
            print("H", ph, "G", pg, " ".join(out))
            sys.stdout.flush()
