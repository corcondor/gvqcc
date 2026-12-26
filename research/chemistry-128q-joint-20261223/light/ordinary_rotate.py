"""Search a new 77th row in H and rotate low factors inside W.

This is an exact construction on the 991 ordinary addresses only.
It is not a KMB. No assumption about the exceptional columns is tested.
"""
import json
import random
import numpy as np
from inner import M, add, addresses, apply, bs, ids, null, orth, rank, red, word
from ordinary_bound import column, rank_one, trace, transpose
from block39 import block, rectangles

C = (1 << 76) - 1


def form(a, b, z):
    # The failure of extrapolation to commute with multiplication.
    return ((a & b & z).bit_count() ^ ((a & z).bit_count() & (b & z).bit_count())) & 1


def extend(a, z):
    return a | (((a & z).bit_count() & 1) << 76)


def companion(a, z):
    # Wires a and x have form(a,x,z) = 1 iff this mask pairs to 1 with x.
    return (a & z) if (a & z).bit_count() % 2 == 0 else z & ~a


def boundary(target, W, S, h, directions):
    Y = [column(v, 0) for v in target]
    eqs = [column(v, 0) for v in [M]+addresses]
    eqs += [apply(Y, q) for q in orth(S, 30)]
    eqs += [column(v, 0) ^ column(v, x) for x in (1, 2) for v in target]
    coeff = transpose(eqs, 77)
    r, base = red(bs(coeff[:76]), coeff[76])
    assert not r
    choices = [base]
    for a in null(coeff[:76]):
        choices.extend([b ^ a for b in choices])
    V = np.array([[(v >> (32*j)) & 0xffffffff for j in range(3)] for v in choices],
                 dtype=np.uint32)

    def evaluate(t):
        z = ((V[:, 0] & np.uint32(t & 0xffffffff)) ^
             (V[:, 1] & np.uint32((t >> 32) & 0xffffffff)) ^
             (V[:, 2] & np.uint32((t >> 64) & 0xffffffff)))
        for j in (16, 8, 4, 2, 1):
            z ^= z >> j
        return z & 1

    def inside(R, generators):
        Q = R.copy()
        B = bs(generators)
        for j in sorted(B, reverse=True):
            Q ^= ((Q >> j) & 1)*np.uint32(B[j][0])
        return Q == 0

    R = np.zeros(len(V), dtype=np.uint32)
    for j, d in enumerate(Y):
        R ^= (evaluate(d) ^ np.uint32(d >> 76)) << j
    singles = []
    for i, s in enumerate(S):
        if W[2*i] and W[2*i+1]:
            a, b = h[2*i:2*i+2]
            R ^= (evaluate(a & b) ^ (evaluate(a) & evaluate(b)))*np.uint32(s)
        elif W[2*i] or W[2*i+1]:
            singles.append(s)
    # Even with arbitrary bits along every single direction, changing
    # the space H alone while otherwise leaving the original pairs intact
    # cannot delete the high-only product.
    assert not inside(R, singles).any()
    possible = [choices[int(i)] for i in np.flatnonzero(inside(R, singles+directions))]
    return len(choices), possible


def explicit(k, normal, W, S, triples, z, emit=None):
    """Produce actual low and high controls and check the entire ordinary table."""
    target = [a ^ b for i, (a, b) in enumerate(zip(word(k-1), word(k))) if i % 7 != 6]
    Y = transpose(target, 1219)
    full = []
    single = []
    R = 0
    for j, v in enumerate(target):
        a = column(v, 0)
        R ^= (((a >> 76) ^ (a & z).bit_count()) & 1) << j
    for s, a, b, u, v in triples:
        R ^= form(a, b, z)*s
        if not v:
            assert not a
            t = companion(b, z)
            if t:
                single.append((len(full), s, t & -t))
        full.append([s, a, b, u, v])
    r, what = red(bs([s for _, s, _ in single]), R)
    if r:
        return None
    for i in ids(what):
        pos, s, t = single[i]
        full[pos][1] = t
    assert len(full) == len(S)-1
    checkW = []
    F = bs(W)
    for s, a, b, u, v in full:
        for l in (u, v):
            t = sum(s << (30*j) for j in ids(l))
            assert not red(F, t)[0]
            checkW.append(t)
    assert rank(checkW) == len(F)
    assert all(extend(column(a, 0) & C, z) == column(a, 0) for a in [M]+addresses)
    controls = [(s, extend(a, z), extend(b, z), u << 1, v << 1) for s, a, b, u, v in full]

    def value(y, j):
        total = 0
        for s, a, b, u, v in controls:
            if ((a >> y) ^ (u >> j)) & ((b >> y) ^ (v >> j)) & 1:
                total ^= s
        return total

    hi = [Y[16*y] ^ value(y, 0) for y in range(77)]
    low = [Y[x] ^ value(0, j) ^ hi[0] for j, x in enumerate(normal)]
    assert all(extend(a & C, z) == a for a in transpose(hi, 30))
    n = 0
    for y in range(77):
        for j, x in enumerate(normal):
            if 16*y+x < 1219:
                assert hi[y] ^ low[j] ^ value(y, j) == Y[16*y+x]
                n += 1
    assert n == 991
    if emit is not None:
        emit(k, normal, z, controls, hi, low)
    return n


def solve(k, emit=None):
    normal, W, S, _ = trace(k)
    target = [a ^ b for i, (a, b) in enumerate(zip(word(k-1), word(k))) if i % 7 != 6]
    F = bs(W)
    coords = []
    for t in rectangles(k, normal):
        r, m = red(F, t)
        assert not r
        coords.append(m)
    assert rank(coords) == 75
    original = transpose([0]+coords, len(W))
    h = [original[j ^ 1] for j in range(len(W))]
    I = block(S)
    count, choices = boundary(target, W, S, h, [S[i] for i in I])
    result = dict(bank=k, checked=count, fixed_pair_hits=0, selected=len(choices))
    if not choices:
        return result
    out = rank_one(W, S)
    cluster = bs([S[i] for i in I])
    G = [s for s in out if not red(cluster, s)[0]]
    full = [s for s in G if len(out[s]) >= 3]
    partial = [(s, m) for s in G for m in out[s]]
    orig = [S[i] for i in I if W[2*i] and W[2*i+1]]
    active = [j for j, v in enumerate(W) if v and j//2 in I]
    assert len(orig) == 38 and len(active) == 77

    def low(s, m):
        t = apply(W, m)
        return sum((1 << j) for j in range(12) if (t >> (30*j)) & ((1 << 30)-1))

    other = []
    for i, s in enumerate(S):
        if i in I or not (W[2*i] or W[2*i+1]):
            continue
        j = 2*i if W[2*i] else 2*i+1
        other.append((s, h[j], h[j ^ 1], low(s, 1 << j), low(s, 1 << (j ^ 1))))
    Y0 = [column(v, 0) for v in target]
    remainder = {z: sum((((w >> 76) ^ (w & z).bit_count()) & 1) << j for j, w in enumerate(Y0))
                 for z in choices}
    rng = random.Random(k)
    for iteration in range(400):
        pairs = orig if not iteration else rng.sample(full, 38)
        V = []
        for s in pairs:
            L = out[s]
            V.extend(L[:2] if len(L) == 3 else rng.sample(L, 2))
        if rank(V) < 76:
            continue
        for s, m in partial:
            B = bs(V+[m])
            if len(B) < 77:
                continue
            coeff = [0]*77
            for j in active:
                r, combo = red(B, 1 << j)
                assert not r
                for l in ids(combo):
                    coeff[l] ^= original[j]
            triples = list(other)
            for i, t in enumerate(pairs):
                triples.append((t, coeff[2*i+1], coeff[2*i], low(t, V[2*i]), low(t, V[2*i+1])))
            triples.append((s, 0, coeff[76], low(s, m), 0))
            for z in choices:
                # First reject choices whose remaining output cannot be
                # supplied by the free high companion of a single low factor.
                rem = remainder[z]
                for t, a, b, u, v in triples:
                    rem ^= t*form(a, b, z)
                if red(bs([t for t, a, b, u, v in triples if not v]), rem)[0]:
                    continue
                n = explicit(k, normal, W, S, triples, z, emit)
                if n:
                    result.update(iteration=iteration, extrapolate=z, single=hex(s),
                                  ordinary_addresses=n, mixed=len(triples))
                    return result
    return result


if __name__ == "__main__":
    print(json.dumps([solve(k) for k in (2, 3, 4, 6, 8, 9, 10, 12, 13, 14)], indent=2))
