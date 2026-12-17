# degree1.py -- GF(2) algebraic degree (ANF) of the exact root bits on care-set subcubes => multiplicative-complexity
# lower bounds (MC >= deg - 1) for the exact isqrt block E (ops 823-1789) and per-stage prefixes.
#   cube A: x in [2^20, 2^21) (k=0): N = x, N21=0, N20=1, free N19..N0            (20 variables, all in the care set)
#   cube B: x in [2^19, 2^20) (k=1): N = 4x, N21=1, N1=N0=0, free N20..N2          (19 variables, all in the care set)
import sys, json, math
import numpy as np


def mobius(f, n):
    f = f.copy()
    for i in range(n):
        g = f.reshape(-1, 2, 1 << i)
        g[:, 1, :] ^= g[:, 0, :]
    return f


def degree(f, n):
    a = mobius(f, n)
    idx = np.flatnonzero(a)
    if len(idx) == 0:
        return -1
    pc = np.bitwise_count(idx.astype(np.uint64))
    return int(pc.max())


def isqrt_vec(M):
    r = np.floor(np.sqrt(M.astype(np.float64))).astype(np.int64)
    r = np.where(r * r > M, r - 1, r)
    r = np.where((r + 1) * (r + 1) <= M, r + 1, r)
    return r


res = {}
for cube, (lo, n, shift) in {'A_k0': (1 << 20, 20, 0), 'B_k1': (1 << 19, 19, 2)}.items():
    xs = np.arange(lo, lo << 1, dtype=np.int64)
    N = xs << shift
    M = N << 30
    r = isqrt_vec(M)                       # 26-bit root, r1 = 1
    out = {}
    for j in range(2, 16):
        bit = ((r >> (26 - j)) & 1).astype(np.uint8)
        out['r%d' % j] = degree(bit, n)
    # restoring remainder after 13 stages (exact): R13 = (N<<4) - q13^2 ; window bits
    q13 = r >> 13
    R13 = (N << 4) - q13 * q13
    for b in range(0, 15):
        out['R13_%d' % b] = degree(((R13 >> b) & 1).astype(np.uint8), n)
    res[cube] = out
    print(cube, json.dumps(out), flush=True)
json.dump(res, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/degree1.json', 'w'), indent=1)
