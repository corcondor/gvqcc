"""Necessary test (mod 2) for folding a T gate: is its mask m an XOR of rotation columns (+ones)?"""
import sys, pickle, numpy as np
D = np.load(sys.argv[1]); A = D["A"]; N = A.shape[0]
dy = pickle.load(open(sys.argv[2], "rb"))
def gf2(M, y):
    Z = np.c_[M, y].astype(np.uint8); r = 0
    for c in range(M.shape[1]):
        p = np.flatnonzero(Z[r:, c])
        if not len(p): continue
        p = p[0] + r; Z[[r, p]] = Z[[p, r]]
        rows = np.flatnonzero(Z[:, c]); rows = rows[rows != r]
        Z[rows] ^= Z[r]; r += 1
        if r == len(Z): break
    return not Z[r:, -1].any()
rng = np.random.default_rng(0); S = rng.choice(N, 4000, replace=False)
for n, wt, m in dy:
    mu = np.unpackbits(m, bitorder="little", count=N)
    M = np.c_[A[S], np.ones(len(S), np.uint8)]
    print(n, wt, "popcount", int(mu.sum()), "mod2 combination possible on sample:", gf2(M, mu[S]))
