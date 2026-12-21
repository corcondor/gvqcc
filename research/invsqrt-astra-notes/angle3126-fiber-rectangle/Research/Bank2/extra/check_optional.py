"""Check every subset of 13 additional columns using the fixed W31 table."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'checks'))
from check2 import (M, B, H, C, W, Y, g, h, inactive, options, baseline, result, sample,
                    dot, apply, vals, bits, row, transpose, coef, null, basis, span, expanded, reduce_row)
import math
from collections import Counter
import itertools, json

extra = {y: a[0] for y, a in enumerate(options) if a and y not in Y}
assert len(extra) == 13 and all(len(options[y]) == 1 and not g >> y & 1 for y in extra)
assert inactive == [1, 20, 23, 60, 70]
outside = C ^ sum(1 << y for y in [*Y, *extra])
Q0, Q1 = transpose(baseline, 2)
F = [{l: result(y, l) for l in a} for y, a in enumerate(options)]
# H coordinates for an arbitrary 77-bit vector. The high 25 coordinates
# vanish precisely for functions in H.
full = basis(H + [1 << i for i in range(77) if i not in B])
C52 = (1 << 52) - 1
dec = [coef(full, 1 << y) for y in range(77)]
basis_dual = transpose(dec, 77)
Hval = transpose(H, 77)
# A 77-bit covector has a 52-bit restriction to H. Accelerate this linear
# restriction with ten byte tables, and compute the pullback of each label.
tables = [list(vals(Hval[i:i+8] + [0] * max(0, i+8-77))) for i in range(0, 77, 8)]
pull = {l: apply(basis_dual, l) for t in options for l in t}


def restrict(t):
    v = 0
    for table in tables:
        v ^= table[t & 255]
        t >>= 8
    return v


def push(A, lhs, rhs):
    while lhs:
        j = lhs.bit_length()-1
        if j not in A:
            A[j] = lhs, rhs
            return True
        u, v = A[j]
        lhs ^= u
        rhs ^= v
    return not rhs


def possible(v, vc, eta, imposed):
    """Allow all u in H, with linear constraints for the prescribed v."""
    A = {}
    # The 25 quotient equations force uv to lie in H.
    for a in basis_dual[52:]:
        push(A, restrict(v & a), 0)
    for l in imposed.values():
        push(A, l, 0)
    optional_rows = []
    for y in [*Y, *(j for j in imposed if j not in Y)]:
        coeffs = []
        for l in ([imposed[y]] if y in imposed else options[y]):
            dv = dot(l, vc)
            vb = dv ^ ((v >> y) & 1)
            # lambda(uv) + u(y) lambda(v) + lambda(u) v_b
            lhs = restrict(pull[l] & v) ^ (Hval[y] if dv else 0) ^ (l if vb else 0)
            rhs = vb ^ dot(eta, F[y][l])
            coeffs.append((lhs, rhs))
        if len(coeffs) == 1:
            if not push(A, *coeffs[0]):
                return False
        else:
            optional_rows.append(coeffs)
    for eqs in itertools.product(*optional_rows):
        trial = dict(A)
        if all(push(trial, *eq) for eq in eqs):
            return True
    return False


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
    T.extend(1 << (153+y) for y in extra)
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



def run():
    row_hist, attempts, found = Counter(), 0, 0
    for values in itertools.product(*(options[y] for y in inactive)):
        L = dict(zip(inactive, values))
        X = null(transpose(values, 52))
        A = [apply(H, h) for h in X]
        assert len(A) == 47
        # v(y) must equal the prescribed Q combination on all outside rows.
        T = null([x & outside for x in A + [Q0, Q1]])
        assert len(T) == 17
        V = [apply(X, t & ((1 << len(X))-1)) for t in T]
        Vval = [apply(H, m) for m in V]
        changed = [q & sum(1 << y for y in extra) for q in [Q0, Q1]]
        exmask = sum(1 << y for y in extra)
        vc = v = eta = 0
        for j in range(1, 1 << len(T)):
            i = (j & -j).bit_length()-1
            vc ^= V[i]
            v ^= Vval[i]
            eta ^= T[i] >> len(X)
            attempts += 1
            if not v:
                continue
            forced = (v & exmask) ^ apply(changed, eta)
            if any(dot(extra[y], vc) for y in bits(forced)):
                continue
            if not eta and not forced and not any((v >> y) & 1 for y in inactive):
                # At every inactive cell, including any additional zero-g
                # column, lambda(uv) = v(y) = 0. The product cannot grow K.
                continue
            imposed = {**L, **{y: extra[y] for y in bits(forced)}}
            row_hist[forced.bit_count()] += 1
            if possible(v, vc, eta, imposed):
                found += 1
    mixed = 0
    for t in itertools.product(*(options[y] for y in Y)):
        X, Z, K = expanded(dict(zip(Y, t)))
        mixed += mixed_activation(X, Z, K)
    assert not found and not mixed
    return dict(parent=sample["parent"], initial_rank=len(W), optional_columns=list(extra),
                configurations=math.prod(len(options[y]) for y in Y) * (1 << len(extra)),
                examined_nonzero_parameter_vectors=attempts,
                linear_systems=sum(row_hist.values()),
                linear_systems_by_forced_count=dict(sorted(row_hist.items())),
                feasible_relaxations=found, ac_relaxations=16, ac_feasible=mixed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(json.dumps(run(), indent=2))
