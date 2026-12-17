# ranges1.py -- exact (all x>=4 and x<=3 separately) ranges of the non-restoring remainder Rn_j and restoring R_j,
# per isqrt stage j = 1..15 on N<<4 (13 pairs) extended; reports min/max and the bits needed (two's complement).
import sys, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np, fsim
from heavy import heavy
with heavy('fwd_isqrt ranges1'):
    xs = np.arange(4, fsim.NX + 1, dtype=np.int64)
    qd = fsim.quantities(xs); N = qd['N']
    NP = 15
    NN = N << (2 * (NP - 11))
    Q = np.zeros(len(xs), dtype=np.int64); Rn = np.zeros(len(xs), dtype=np.int64); R = np.zeros(len(xs), dtype=np.int64)
    res = {}
    for j in range(1, NP + 1):
        pair = (NN >> (2 * NP - 2 * j)) & 3
        T = 4 * R + pair - (4 * Q + 1)
        Rn = np.where(Rn >= 0, 4 * Rn + pair - (4 * Q + 1), 4 * Rn + pair + (4 * Q + 3))
        ok = T >= 0
        R = np.where(ok, T, 4 * R + pair)
        Q = 2 * Q + ok
        lo, hi = int(Rn.min()), int(Rn.max())
        bits = max(int(hi).bit_length(), int(-lo - 1).bit_length()) + 1
        res[j] = dict(Rn_min=lo, Rn_max=hi, Rn_bits_twos=bits, R_max=int(R.max()), q_min=int(Q.min()), q_max=int(Q.max()),
                      frac_neg=round(float((Rn < 0).mean()), 4),
                      tight_hi=int((Rn == 2 * Q).sum()), tight_lo=int((Rn == -(2 * Q + 1)).sum()))
        print(j, json.dumps(res[j]), flush=True)
    json.dump(res, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/ranges1.json', 'w'), indent=1)
    # top pair distribution (care set) and k histogram
    tp = (N >> 20) & 3
    print('top pair counts', {int(v): int(c) for v, c in zip(*np.unique(tp, return_counts=True))})
    print('k counts', {int(v): int(c) for v, c in zip(*np.unique(qd['k'], return_counts=True))})
