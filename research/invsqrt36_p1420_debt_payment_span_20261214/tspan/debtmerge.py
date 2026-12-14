# Debt XOR-merging test (new lever, not covered by quadspan/quadsig/quadcubic, which test each debt alone).
# Phase owed after the HMRs: sum_i b_i v_i(x).  If v_j = sum_{i in S} v_i + l  with l Clifford-payable after the
# relevant HMRs, then  b_j v_j + sum_S b_i v_i = sum_S (b_i xor b_j) v_i + b_j l :  debt j's (paid) payment disappears,
# the payments of v_i keep probability 1/2 (now conditioned on b_i xor b_j, expressible with 'BIT_INVERT bX if bY').
# So the number of non-Clifford payments is bounded below by rank({v_i} mod C) -- this script measures that rank.
# Most permissive version first: C = L_{k0} (multi-cut linear span after the EARLIEST debt considered; L_k shrinks
# with k), so 'no dependency' here closes the lever for every timing.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
import quadspan_lib as QL

C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
xs = QL.sample(NS); NW = len(xs) // 64
t0 = time.time()
segs, debts, depth = clean_segments(C, xs)
G = [r[0] for r in json.load(open('tspan/consumers.json'))]
cost = {r[0]: r[2] for r in json.load(open('tspan/consumers.json'))}
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
print('setup %.0fs; clean debts %d, gating %d (on sample: %d)' % (time.time() - t0, len(debts), len(G), sum(k in debts for k in G)), flush=True)

def Lspan(k):
    rows = [ALL]
    for s in segs:
        lo = max(s['t1'], k) + 1; hi = s['t2']
        if any(depth[tt] == 0 for tt in range(lo, min(hi, lo + 4000) + 1)): rows.append(s['v'])
    return rows

def rank_reduce(rows):
    """GF(2) elimination; returns list of (pivot word, bit) and reduced row matrix."""
    A = np.stack(rows).copy(); piv = []; keep = []
    for i in range(A.shape[0]):
        nz = np.flatnonzero(A[i])
        if len(nz) == 0: continue
        w = int(nz[0]); x = int(A[i, w]); b = (x & -x).bit_length() - 1
        col = ((A[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool); col[i] = False
        if col.any(): A[col] ^= A[i]
        piv.append((w, b)); keep.append(i)
    return A[keep], piv

def reduce_vec(R, piv, v):
    v = v.copy()
    for i, (w, b) in enumerate(piv):
        if (int(v[w]) >> b) & 1: v ^= R[i]
    return v


# Timing-correct version: debt j can only be merged into payments that happen AFTER k_j (when b_j is known);
# l must consist of Z on clean segment values at top-level times after k_j.
cons = {r[0]: r[4] for r in json.load(open('tspan/consumers.json'))}
pool = [k for k in G if k in debts]
hits = []
for j in pool:
    cand = [i for i in pool if i != j and min(cons[i]) > j]
    rows = Lspan(j); nL = len(rows)
    R, piv = rank_reduce(rows)
    vj = reduce_vec(R, piv, debts[j][1])
    if not vj.any():
        print('debt %d: already linear after k (should not happen for a gating debt)' % j); continue
    # add candidate debts one by one (reduced mod L_j), test membership of vj
    B = []; P = []; comb = []
    for i in cand:
        v = reduce_vec(R, piv, debts[i][1]); c = {i}
        for t, (w, b) in enumerate(P):
            if (int(v[w]) >> b) & 1: v ^= B[t]; c ^= comb[t]
        if v.any():
            nz = np.flatnonzero(v); w = int(nz[0]); x = int(v[w]); b = (x & -x).bit_length() - 1
            B.append(v); P.append((w, b)); comb.append(c)
    r = vj.copy(); used = set()
    for t, (w, b) in enumerate(P):
        if (int(r[w]) >> b) & 1: r ^= B[t]; used ^= comb[t]
    ok = not r.any()
    print('debt %5d (cost %.3f): candidates after k %3d, rank %3d, L dim %d -> %s' %
          (j, cost.get(j, 0), len(cand), len(B), len(piv), ('MERGEABLE with %s' % sorted(used)) if ok else 'no'), flush=True)
    if ok: hits.append((j, sorted(used)))
json.dump(hits, open('tspan/debtmerge_hits.json', 'w'))
print('DONE: mergeable debts', len(hits))
