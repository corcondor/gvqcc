"""Carry observability / masked proxy bounds for Syed Asad Ali's InvSqrt derivative."""
from itertools import combinations
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pair'))
from endpoint import A, SHA, bits, cases, exit_values, s, sym

ONE = sym.ALL


def observe(q, wires, p, r, E, i):
    """Flip p_i and r_{i-1} simultaneously, then evaluate the parent suffix."""
    a = [q[k] for k in A] + [ONE]
    w = [q[k] for k in wires[1:]]
    t = w[9] ^ w[10]
    P, R = p[i] ^ ONE, r[i-1] ^ ONE
    allowed = t ^ p[i] ^ r[i-1] if i < 7 else ONE
    changed = 0
    bins, traces = [], []
    for j in range(i, 8):
        traces.append((p[j] ^ P, r[j-1] ^ R))
        z = w[j+1] ^ (a[j+1] ^ t if j < 7 else w[10]) ^ P ^ R
        assert j != i or z == E[i]
        changed |= z ^ E[j]
        R ^= (a[j] ^ R) & z
        if j < 7:
            P ^= (a[j+1] ^ P) & (w[j+1] ^ P)
        bins.append(allowed & E[j])
        allowed &= ONE ^ E[j]
    changed |= R ^ r[7]  # last XOR into the high output
    assert changed == ONE ^ sum(bins)
    # On the free set both displacements are 1 up to and including the
    # first j with E_j=1. Check every coefficient of the residual sign.
    for k, (left, right) in enumerate(traces):
        assert left & ~changed == right & ~changed == sum(bins[k:])
    counts = [m.bit_count() for m in bins]
    # bit j-i of beta = residual coefficient of p_j XOR that of r_(j-1).
    by_branch = [
        sum(n for k, n in enumerate(counts)
            if not (beta & ((2 << k)-1)).bit_count() % 2)
        for beta in range(1 << len(counts))
    ]
    return changed, dict(column=i, data_required=changed.bit_count(),
                         free_by_first_one=counts, free_by_residual_beta=by_branch)


def insert(B, z, label=0):
    """Column elimination. Return the relation label on dependence."""
    while z and (j := z.bit_length()) in B:
        v, tag = B[j]
        z ^= v
        label ^= tag
    if z:
        B[z.bit_length()] = z, label
        return None
    return label


def rank(vectors):
    B = {}
    for v in vectors:
        insert(B, v)
    return len(B)


def quadratic(B, V):
    for u, v in combinations(V, 2):
        insert(B, u & v)


def obstruction(U, y):
    """Can y be L+AB with L,A,B in U? Apply necessary factor conditions."""
    B = {}
    for v in U:
        assert insert(B, v) is None
    C = B.copy()
    quadratic(C, U)
    qdim = len(C)
    K = []
    for v in U:
        # Return the actual vector in K as the dependence label.
        z = insert(C, v & y, v)
        if z is not None:
            K.append(z)
    assert rank(K) == len(K)
    quadratic(B, K)
    d = len(B)
    insert(B, y)
    return dict(dim_U=len(U), dim_Q=qdim, dim_K=len(K),
                dim_U_plus_KK=d, with_high_output=len(B))


def restrict(mask, n):
    # An impossibility on these rows implies impossibility on the full domain.
    def buf(v):
        return np.frombuffer(v.to_bytes((sym.N+7)//8, 'little'), dtype=np.uint8)
    domain = np.flatnonzero(np.unpackbits(buf(mask), bitorder='little'))
    idx = np.random.default_rng(123).choice(domain, n, replace=False)
    at, bit = (idx >> 3), (idx & 7).astype(np.uint8)

    def cut(v):
        b = (buf(v)[at] >> bit) & 1
        return int.from_bytes(np.packbits(b, bitorder='little'), 'little')
    return cut, hashlib.sha256(idx.astype('<u4').tobytes()).hexdigest()


def bounds(q, p, r, masks, i, j):
    # Restrict to rows on which *all* the requested separate proxies equal p.
    h = min(j, 6)
    M = ONE
    for k in range(max(i, 1), h+1):
        M &= masks[k]
    n = 32768 if i == 0 and j == 7 else 16384
    cut, sha = restrict(M, n)
    X = [ONE] + [x for x in q if x]
    V = X + p[:i] + r[:i-1] if i else X
    W = V + [p[k] ^ r[k-1] if k else p[0] for k in range(i, j+1)]
    if j == 7:
        W.append(r[7])
    T = W + p[max(i, 1):h+1]
    dims = [rank(map(cut, vs)) for vs in (V, W, T)]
    assert dims == [len(V), len(W), len(T)]
    out = dict(columns=[i, j], common_inputs=M.bit_count(), sample_rows=n, sample_sha256=sha,
               ranks=dims, rank_bound=dims[2]-dims[0])
    if j == 7:
        U = X + p[:7] + r[:6] + [p[7] ^ r[6]]
        out['high_test'] = obstruction(list(map(cut, U)), cut(r[7]))
    out['lower_bound'] = out['rank_bound'] + (j == 7 and out["high_test"]["with_high_output"] > out["high_test"]["dim_U_plus_KK"])
    return out


def run():
    state = sym.State()
    rows = []
    for pair, start, t0, end, wires in cases():
        state.apply(s[state.clock:t0])
        q = bits(state.q)
        _, p, r, _, E, _, _ = exit_values(q, wires)
        masks = {}
        rec = []
        for i in range(1, 8):
            masks[i], item = observe(q, wires, p, r, E, i)
            rec.append(item)
        rows.append(dict(pair=pair, span=[start, end], masks=rec,
                         triples=[bounds(q, p, r, masks, i, i+2) for i in range(6)],
                         whole=bounds(q, p, r, masks, 0, 7)))
        print('PASS', pair, file=sys.stderr)
    return dict(parent=SHA, inputs=sym.N, cases=rows)


if __name__ == '__main__':
    print(json.dumps(run(), separators=(',', ':')))
