# degree2.py -- per-stage-prefix MC lower bounds: max ANF degree over the stage-j outputs (r2..rj and all bits of the
# non-restoring remainder Rn_j, two's complement j+2 bits) on care subcubes A (k=0, 20 vars) and B (k=1, 19 vars).
import sys, json
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
from degree1 import degree
res = {}
for cube, (lo, n, shift) in {'A_k0': (1 << 20, 20, 0), 'B_k1': (1 << 19, 19, 2)}.items():
    xs = np.arange(lo, lo << 1, dtype=np.int64)
    N = xs << shift
    NP = 13
    NN = N << (2 * (NP - 11))
    Q = np.zeros(len(xs), dtype=np.int64); Rn = np.zeros(len(xs), dtype=np.int64)
    out = {}
    for j in range(1, NP + 1):
        pair = (NN >> (2 * NP - 2 * j)) & 3
        Rn = np.where(Rn >= 0, 4 * Rn + pair - (4 * Q + 1), 4 * Rn + pair + (4 * Q + 3))
        Q = 2 * Q + (Rn >= 0)
        if j < 2:
            continue
        dr = degree((Q & 1).astype(np.uint8), n)
        dR = max(degree(((Rn >> b) & 1).astype(np.uint8), n) for b in range(j + 2))
        out[j] = dict(deg_rj=dr, max_deg_Rn=dR, LB=max(dr, dR) - 1)
    res[cube] = out
    print(cube, json.dumps(out), flush=True)
json.dump(res, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/degree2.json', 'w'), indent=1)
