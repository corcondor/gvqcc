"""Generate the cubic gate pairs, and contract their nine-index tensors.

Generating graphs requires only Python 3. The contraction uses NumPy (int64).
The fixed choices tested here are examples, not the interpolation proof.
"""
from itertools import product
from functools import lru_cache
import os
for var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[var] = '1'

I = 'abucdvefw'
D = 'baudcvefw'
S = 'baucdvfew'
X = 'cdvabufew'
MOD = 1009
TARGET = ((3, 5, 7, 17, 37, 47), (5, 11, 13, 23, 41, 53), (7, 13, 19, 29, 43, 59),
          (17, 23, 29, 31, 71, 73), (37, 41, 43, 71, 79, 83), (47, 53, 59, 73, 83, 89))


def act(g, word):
    return ''.join(g[I.index(x)] for x in word)


def roles(compact):
    return ('acbduevwf', [S, X]) if compact else ('aucedfvwb', [D, S, X])


def blueprint(q):
    if q < 2:
        raise ValueError('These concrete examples start at q=2.')
    cells = list(range(1, q+1))
    while len(cells) > 1:
        cells = [(cells[0], x) for x in cells[1:]]
    return cells[0]


def graph(q, crossed=False, compact=True):
    """Return the vertex count and a plain zero-based list of unordered edges."""
    n, edges = 0, []
    def reserve(k):
        nonlocal n
        base = n
        n += k
        return base
    def add(x, y):
        edges.append(tuple(sorted((x, y))))
    pattern, generators = roles(compact)
    reps = [I]
    for g in generators:
        reps += [act(g, h) for h in reps]
    L = len(reps)
    def gate():
        t = {v: reserve(L-1) for v in I}
        for i in t.values():
            for j in range(2, L):
                add(i+j//2-1, i+j-1)
        for i, g in enumerate(reps):
            base = reserve(7)
            for j in range(2, 8):
                add(base+j//2-1, base+j-1)
            for j, v in enumerate(act(g, pattern)):
                add(base+(3+j//2 if j < 8 else 0), t[v]+(i+L)//2-1)
        return [tuple(t[x] for x in I[j:j+3]) for j in (0, 3, 6)]
    def star(pins, j):
        a, b, u = pins
        center = reserve(1)
        add(b, center)
        add(u, center)
        for _ in range(j):
            v = reserve(6)
            add(a, v)
            for x, y in product(range(3), range(3, 6)):
                if (x, y) != (0, 3):
                    add(v+x, v+y)
            a = v+3
        add(a, center)
    def attach(pins, cell):
        if isinstance(cell, int):
            star(pins, cell)
        else:
            a, b, c = gate()
            attach(a, cell[0])
            attach(b, cell[1])
            for old, new in zip(pins, c):
                add(old, new)
    a, b, (e, f, w) = gate()
    left, right = blueprint(q)
    attach(a, left)
    attach(b, right)
    star((f, e, w) if crossed else (e, f, w), 1)
    assert len(set(edges)) == len(edges) and all(0 <= a < b < n for a, b in edges)
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    colors, stack = {0: 0}, [0]
    while stack:
        i = stack.pop()
        assert len(adj[i]) == 3
        for j in adj[i]:
            if j not in colors:
                colors[j] = 1-colors[i]
                stack.append(j)
            assert colors[i] != colors[j]
    assert len(colors) == n
    return n, sorted(edges)


def contract(q, matrix, compact=True):
    import numpy as np
    A = np.array(matrix, dtype=np.int64)
    s = len(A)
    assert 2 <= s <= 6 and A.shape == (s, s) and np.array_equal(A, A.T)
    assert A.min() >= 0 and A.max() < MOD
    # Every product below is reduced before the next contraction; in
    # particular s^3*(MOD-1)^4 fits in int64. No floating point routines.
    K = np.zeros_like(A)
    for z in product(range(s), repeat=6):
        p = 1
        for i, j in product(range(3), range(3, 6)):
            if (i, j) != (0, 3):
                p = (p*int(A[z[i], z[j]])) % MOD
        K[z[0], z[3]] += p
    P = (A @ (K % MOD)) % MOD
    def star(j):
        U = A
        for _ in range(j):
            U = P @ U % MOD
        return np.einsum('ia,ja,ka->ijk', U, A, A) % MOD
    def cross_edges(T):
        for _ in range(T.ndim):
            T = np.tensordot(T, A, axes=(0, 0)) % MOD
        return T
    pattern, generators = roles(compact)
    # Contract a single factor from the four paired leaves towards its center.
    pair = star(0).reshape(s, s*s)
    side = np.einsum('is,sj,sk->ijk', A, pair, pair) % MOD
    T = np.einsum('iab,icd,ie->abcde', side, side, A).reshape((s,)*9) % MOD
    T = T.transpose(tuple(pattern.index(c) for c in I))
    for g in generators:
        T = T * T.transpose(tuple(I.index(c) for c in g)) % MOD
        if g != X:
            T = cross_edges(T)
    for g in (D, S, X):
        assert np.array_equal(T, T.transpose(tuple(I.index(c) for c in g)))
    gate = T.reshape(s**3, -1)
    @lru_cache(None)
    def message(cell):
        if isinstance(cell, int):
            return star(cell)
        def incoming(x):
            v = message(x)
            return (v if isinstance(x, int) else cross_edges(v)).reshape(-1)
        l, r = map(incoming, cell)
        mid = (l @ gate % MOD).reshape(s**3, s**3)
        return (r @ mid % MOD).reshape(s, s, s)
    f = message(blueprint(q))
    if s <= q:
        assert np.array_equal(f, f.swapaxes(0, 1))
    C = star(1)
    return [int((f*cap).sum() % MOD) for cap in (C, C.swapaxes(0, 1))]


def target(s):
    return [row[:s] for row in TARGET[:s]]


if __name__ == '__main__':
    import argparse, json
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('q', type=int, choices=range(2, 8))
    ap.add_argument('--cross', action='store_true')
    ap.add_argument('--eight', action='store_true', help='use eight factors instead of four')
    args = ap.parse_args()
    n, edges = graph(args.q, args.cross, not args.eight)
    print(json.dumps(dict(n=n, edges=edges), separators=(',', ':')))
