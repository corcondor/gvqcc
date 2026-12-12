"""Three-column data-product lower bounds for Syed Asad Ali's InvSqrt, early36."""
from collections import Counter
from functools import reduce, lru_cache
from itertools import combinations
from operator import and_
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pair'))
from endpoint import A, SHA, bits, cases, exit_values, s, sym

def words(columns):
    value = np.zeros(sym.N, dtype=np.uint32)
    for i, bit in enumerate(columns):
        raw = np.frombuffer(bit.to_bytes((sym.N+7)//8, 'little'), dtype=np.uint8)
        value |= np.unpackbits(raw, bitorder='little', count=sym.N).astype('u4') << i
    return value

def project(q, w, m):
    n = m+2
    _, p, r, D, E, seed, b = exit_values(q, w)
    a = [q[j] for j in A]+[sym.ALL]
    y = [q[j] for j in w[1:]]
    t = y[9]^y[10]
    X = [seed, t] if m == 0 else [p[m-1], r[m-2] if m >= 2 else b, t]
    X += y[m:n+1]+a[max(m-1, 0):min(n+1, 7)]
    if n == 7:
        X += [y[8], y[10]]
    R = [b]+r
    Y = [p[i]^R[i] for i in range(m, n+1)]+[r[7] if n == 7 else R[n]]
    # Check that the local coordinates give the claimed upper bound.
    P = seed if m == 0 else p[m-1]
    H = b if m == 0 else R[m-1]
    if m == 0:
        assert H == P^y[0]^a[0]^t
    for i in range(m, n+1):
        P ^= (a[i]^P)&(y[i]^P)
        if i:
            H ^= (a[i-1]^H)&(y[i]^a[i]^t^p[i-1]^R[i-1])
        assert (P, H) == (p[i], R[i])
    if n == 7:
        assert H^((a[7]^H)&(P^H^y[8]^y[10])) == r[7]
        forced = sym.ALL
    else:
        # Simultaneous flip, keeping S_n unchanged. Once a discrepancy is
        # recorded, later values on that input are immaterial.
        P ^= sym.ALL
        H ^= sym.ALL
        forced = 0
        for i in range(n+1, 8):
            P ^= (a[i]^P)&(y[i]^P)
            H ^= (a[i-1]^H)&E[i-1]
            forced |= P^H^p[i]^R[i]
        forced |= (H^r[6])&(sym.ALL^E[7])
    values = words(X+Y+[forced])
    size = 1 << (len(X)+4)
    present = np.bincount(values, minlength=2*size)
    allwords = np.flatnonzero(present[:size]+present[size:])
    assert len(np.unique(allwords % (1 << len(X)))) == len(allwords)
    sample = np.flatnonzero(present[size:])
    return dict(m=m, words=len(allwords), required_inputs=forced.bit_count(),
                required_words=len(sample), bits=len(X),
                digest=hashlib.sha256(sample.astype('<u4').tobytes()).hexdigest(),
                bound=prove(m, len(X), tuple(map(int, sample))))

def insert(B, x, tag=0):
    while x and x.bit_length() in B:
        z, v = B[x.bit_length()]
        x ^= z
        tag ^= v
    if x:
        B[x.bit_length()] = (x, tag)
        return None
    return tag

def basis(X):
    B = {}
    return [x for x in X if insert(B, x) is None]

def span(X):
    result = [0]
    for x in X:
        result += [u^x for u in result]
    return result

def linear(X, mask):
    value = 0
    for i, x in enumerate(X):
        if mask >> i & 1:
            value ^= x
    return value

def degree(X, d):
    B = {}
    for k in range(d+1):
        for factors in combinations(X[1:], k):
            insert(B, reduce(and_, factors, X[0]))
    return B

def polar(n, mask):
    G = [0]*n
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        if mask >> k & 1:
            G[i] ^= 1 << j
            G[j] ^= 1 << i
    return G

def kernels(B, values, offset=0):
    ans = []
    for j, value in enumerate(values):
        v = insert(B, value, 1 << (j+offset))
        if v is not None:
            ans.append(v)
    return ans

def unique_quadratic(X, Y, rank):
    # Track all quadratic representatives, modulo affine functions on the sample.
    assert len(basis(X+Y)) == len(X)+len(Y)
    B = {}
    for x in X:
        insert(B, x)
    pairs = [a&b for a, b in combinations(X[1:], 2)]
    relations = kernels(B, pairs)
    targets = kernels(B, Y, len(pairs))
    assert len(targets) == 1 and targets[0] >> len(pairs) == 1
    reps = [targets[0]^v for v in span(relations)]
    assert min(len(basis(polar(len(X)-1, v))) for v in reps) == rank
    return reps

def dependent_case(X, y):
    # If g*y = g*L with L affine, then g*y belongs to degree <= 2.
    K = kernels(degree(X, 2), [y&x for x in X])
    for mask in span(K):
        if mask < 2:
            continue
        g = linear(X, mask)
        B = {}
        for x in X:
            insert(B, g&x)
        assert insert(B, g&y) is None
    return len(span(K))-2

def first_products(X, G):
    W = span(basis(G))
    assert len(W) == 16
    for i, j in combinations(range(1, 16), 2):
        if (i^j) < j:
            continue
        a, b = W[i], W[j]
        H = G.copy()
        for u in range(len(G)):
            if a >> u & 1:
                H[u] ^= b
            if b >> u & 1:
                H[u] ^= a
        if len(basis(H)) == 2:
            yield linear(X[1:], a)&linear(X[1:], b)

@lru_cache(None)
def prove(m, n, sample):
    columns = [sum(((v >> i)&1) << k for k, v in enumerate(sample)) for i in range(n+4)]
    X = [(1 << len(sample))-1]+columns[:n]
    Y = columns[n:]
    if m == 5:
        low, high = degree(X, 7), degree(X, 8)
        v = len(low)
        assert insert(low, Y[-1]) is None and insert(high, Y[-1]) is not None
        return dict(min_products=7, rank7=v, rank7_with_r7=len(low), rank8=len(high))
    if m == 0:
        reps = unique_quadratic(X, Y, 2)
        rest = unique_quadratic(X+[Y[0]], Y[1:], 4)
        return dict(min_products=5, first_reps=len(reps), second_reps=len(rest),
                    first_min_rank=2, second_min_rank=4)
    reps = unique_quadratic(X, Y, 4)
    assert kernels(degree(X, 3), Y) == [1]
    tests = dependent_case(X, Y[0])
    stats = Counter()
    for mask in reps:
        for h in first_products(X, polar(n, mask)):
            rest = unique_quadratic(X+[h, Y[0]], Y[1:], 4)
            stats[len(rest)] += 1
    return dict(min_products=6, first_min_rank=4, first_reps=len(reps),
                nonconstant_g_tested=tests, dependent_solutions=0,
                first_planes=sum(stats.values()), third_min_rank=4,
                third_reps_histogram=dict(sorted(stats.items())))

def main():
    state = sym.State()
    pairs = []
    for i, start, cut, end, w in cases():
        state.apply(s[state.clock:cut])
        q = bits(state.q)
        pairs.append(dict(pair=i, start=start, cut=cut, end_exclusive=end,
                          windows=[project(q, w, m) for m in range(6)]))
    print(json.dumps(dict(parent=SHA, inputs=sym.N, pairs=pairs), indent=1))

if __name__ == '__main__':
    main()
