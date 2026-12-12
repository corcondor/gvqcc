"""Exact finite-domain check of every nonlinear gate of a 36Q InvSqrt KMB (analysis on
the all-zero HMR coin path; any rewrite must still pass the official verifier, which samples coins).
Reports CCX/CSWAP whose control product is affine in the current wires (free CX rewrite),
and CCZ whose phase product is affine (Z rewrite) or a single quadratic monomial (CZ rewrite)."""
import sys, numpy as np, kickmix as km
N = 3133452; ones = (1 << N) - 1
rows = str(km.Circuit.from_file(sys.argv[1])).splitlines()
x = np.arange(1, N + 1, dtype=np.uint32)
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8), bitorder="little"), "little")
q = [pack((x >> j) & 1) for j in range(22)] + [0] * 14
rng = np.random.default_rng(1)
S = np.r_[np.arange(200), rng.choice(N, 300, replace=False)]
def samp(z):  # bits of z at sample positions
    b = np.frombuffer(z.to_bytes((N + 7) // 8, "little"), np.uint8)
    return np.unpackbits(b, bitorder="little", count=N)[S]
def affine(val, avoid=()):
    cols = [samp(q[i]) for i in range(36)] + [np.ones(len(S), np.uint8)]
    names = [i for i in range(37) if i not in avoid]
    M = np.array([cols[i] for i in names], np.uint8).T
    y = samp(val)
    # solve M c = y over GF(2)
    A = np.c_[M, y].copy(); r = 0; piv = []
    for c in range(M.shape[1]):
        p = np.flatnonzero(A[r:, c])
        if not len(p): continue
        p = p[0] + r; A[[r, p]] = A[[p, r]]
        for k in np.flatnonzero(A[:, c]):
            if k != r: A[k] ^= A[r]
        piv.append(c); r += 1
        if r == A.shape[0]: break
    if A[r:, -1].any(): return None
    sol = [names[c] for i, c in enumerate(piv) if A[i, -1]]
    full = val
    for i in sol: full ^= (q[i] if i < 36 else ones)
    return sol if full == 0 else None
depth = 0; nonlin = 0; hits = []
for n, line in enumerate(rows, 1):
    op, *args = line.split()
    if op == "PUSH_CONDITION": depth += 1; continue
    if op == "POP_CONDITION": depth -= 1; continue
    idx = [int(a[1:]) for a in args if a.startswith("q")]
    if depth or "if" in args: continue  # coin-0 path: every HMR outcome is 0, so conditional ops never run
    if op == "X": q[idx[0]] ^= ones
    elif op == "CX": q[idx[1]] ^= q[idx[0]]
    elif op == "CCX":
        val = q[idx[0]] & q[idx[1]]; nonlin += 1
        s = affine(val, avoid=(idx[2],))
        if s is not None: hits.append((n, line, s))
        q[idx[2]] ^= val
    elif op in ("SWAP", "CSWAP"):
        a, b = idx[-2:]
        m = (q[a] ^ q[b]) & (ones if op == "SWAP" else q[idx[0]])
        if op == "CSWAP":
            nonlin += 1; s = affine(m, avoid=(a, b))
            if s is not None: hits.append((n, line, s))
        q[a] ^= m; q[b] ^= m
    elif op == "HMR": q[idx[0]] = 0
    elif op == "CCZ" and not depth and "if" not in args:
        val = q[idx[0]] & q[idx[1]] & q[idx[2]]; nonlin += 1
        s = affine(val)
        if s is not None: hits.append((n, line, ("Z", s)))
        else:
            for i in range(36):
                for j in range(i + 1, 36):
                    if val == q[i] & q[j]: hits.append((n, line, ("CZ", i, j))); break
print("nonlinear checked", nonlin, "hits", len(hits))
for h in hits: print(*h)
