# dimlb2.py -- window span lower bound on REAL states (sample of x, all k):
#   m_paid([a,b)) >= rank(S_a u S_b u 1) - rank(S_a u 1)   (CCX/CSWAP add one product each; CX/X/SWAP linear; HMR -> 0)
# valid for ANY circuit that maps the start state S_a to the same end state S_b (up to any linear re-encoding of S_b).
import sys, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np, fsim
from heavy import heavy

def rank_rows(rows):
    # rows: list of uint8 arrays -> GF(2) rank via packed uint64 elimination
    M = np.array([np.packbits(r) for r in rows], dtype=np.uint8)
    M = M.view(np.uint8)
    r = 0; n = M.shape[0]
    M = M.copy()
    ncolbits = M.shape[1] * 8
    for c in range(ncolbits):
        byte, bit = c >> 3, 7 - (c & 7)
        col = (M[r:, byte] >> bit) & 1
        idx = np.nonzero(col)[0]
        if len(idx) == 0:
            continue
        p = r + idx[0]
        if p != r:
            M[[r, p]] = M[[p, r]]
        mask = ((M[:, byte] >> bit) & 1).astype(bool); mask[r] = False
        M[mask] ^= M[r]
        r += 1
        if r == n:
            break
    return r

C = fsim.load()
rng = np.random.default_rng(11)
xs = np.unique(np.concatenate([np.arange(4, 600), rng.integers(4, fsim.NX + 1, 6000)]))
WIN = [(836, 937), (881, 1004), (937, 1082), (1004, 1172), (1082, 1270), (1172, 1380), (208, 726), (0, 726), (726, 881), (640, 881)]
with heavy('fwd_isqrt dimlb2'):
    pts = sorted(set([a for a, b in WIN] + [b for a, b in WIN]))
    st = fsim.init_sample(C, xs)
    snaps = {}
    cur = 0
    for p in pts:
        fsim.run_sample(C, st, cur, p); cur = p
        snaps[p] = st.copy()
    one = np.ones(len(xs), dtype=np.uint8)
    out = []
    for a, b in WIN:
        Sa = [snaps[a][q] for q in range(C.nq)] + [one]
        Sb = [snaps[b][q] for q in range(C.nq)]
        ra = rank_rows(Sa); rab = rank_rows(Sa + Sb)
        paid = sum(1 for k in range(a, b) if C.ops[k][1] in ('CCX', 'CSWAP', 'CCZ'))
        res = dict(win=[a, b], paid=paid, rank_start=ra, rank_union=rab, span_LB=rab - ra)
        out.append(res); print(json.dumps(res), flush=True)
json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/dimlb2.json', 'w'), indent=0)
