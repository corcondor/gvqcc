# Fast, full-coverage version of quadspan.py (same question, every candidate time, no subsampling):
#   is a top-level HMR debt v payable by Clifford gates only, as
#     v = const + (Z on clean segment values at top-level times after k)   [multi-cut linear span L]
#               + (CZ between clean wires at ONE top-level time t > k)        [Q_t]
# Membership v in L + Q_t is decided through K=1024 random GF(2) functionals that vanish on L (signatures):
# sig(v) in rowspan(sig(Q_t))  <=>  v in L + Q_t  (false-positive probability ~2^-(1024-dim Q_t), i.e. nil).
# Every hit is re-checked exactly on the sample and must then pass the full-domain CEGAR (quadcegar.py).
import sys, json, time, hashlib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
from heavy import heavy
import quadspan_lib as QL

C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
targets = [int(a) for a in sys.argv[1].split(',')]
STEP = int(sys.argv[2]) if len(sys.argv) > 2 else 1
NS = 4096; KW = 16                     # 1024 functionals
rng = np.random.default_rng(2024)

def rref(rows_in):
    A = rows_in.copy(); piv = []; keep = []
    for i in range(A.shape[0]):
        nz = np.flatnonzero(A[i])
        if len(nz) == 0: continue
        w = int(nz[0]); x = int(A[i, w]); b = (x & -x).bit_length() - 1
        col = ((A[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool); col[i] = False
        if col.any(): A[col] ^= A[i]
        piv.append((w, b)); keep.append(i)
    return A[keep], piv

def functionals(R, piv):
    Sbits = R.shape[1] * 64
    Phi = rng.integers(0, 2**63, size=(Sbits, KW), dtype=np.uint64) ^ (rng.integers(0, 2, size=(Sbits, KW), dtype=np.uint64) << np.uint64(63))
    pidx = np.array([w * 64 + b for (w, b) in piv], dtype=np.int64)
    pmask = np.zeros(Sbits, bool); pmask[pidx] = True
    Phi[pidx] = 0
    bits = np.unpackbits(R.view(np.uint8), axis=1, bitorder='little').astype(bool)
    for i in range(R.shape[0]):
        sel = bits[i] & ~pmask
        Phi[pidx[i]] = np.bitwise_xor.reduce(Phi[sel], axis=0) if sel.any() else 0
    return Phi

def tables(Phi):
    nb = Phi.shape[0] // 8
    T = np.zeros((nb, 256, KW), np.uint64); P = Phi.reshape(nb, 8, KW)
    for bit in range(8):
        m = ((np.arange(256) >> bit) & 1).astype(bool)
        T[:, m, :] ^= P[:, bit, None, :]
    return T

def sigs(T, M):
    Bv = M.view(np.uint8)
    return np.bitwise_xor.reduce(T[np.arange(T.shape[0])[None, :], Bv], axis=1)

def member(Y, v):
    """is v in rowspan(Y)?  (Gauss-Jordan on short rows)"""
    A = Y.copy()
    for i in range(A.shape[0]):
        nz = np.flatnonzero(A[i])
        if len(nz) == 0: continue
        w = int(nz[0]); x = int(A[i, w]); b = (x & -x).bit_length() - 1
        col = ((A[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool); col[i] = False
        if col.any(): A[col] ^= A[i]
        if (int(v[w]) >> b) & 1: v = v ^ A[i]
    return not v.any()

xs = QL.sample(NS); NW = len(xs) // 64
t0 = time.time()
with heavy('quadsig'):
    segs, debts, depth = clean_segments(C, xs)
    nonlin = [k for k, o in enumerate(ops) if o[1] in ('CCX', 'CSWAP', 'HMR', 'R') and depth[k] == 0]
    cand_all = sorted(set(k + 1 for k in nonlin if depth[k + 1] == 0))
    cand = [t for t in cand_all if t > min(targets)][::STEP]
    snaps = [QL.snap_run(C, xs, s, cand) for s in (0, 11, 22)]
clean_at = {}
for t in cand:
    Qs = snaps[0][t]
    clean_at[t] = [w for w in range(NQ) if Qs[w].any() and all(np.array_equal(Qs[w], sn[t][w]) for sn in snaps[1:])]
del snaps[1:]
print('setup %.0fs, candidate times %d' % (time.time() - t0, len(cand)), flush=True)
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
results = []
for k in targets:
    if k not in debts:
        print('debt', k, 'not clean/top-level on sample', flush=True); continue
    q, v = debts[k]
    import os
    if os.environ.get('CTRL') == '1':
        _tc = [t for t in cand if t > k][len([t for t in cand if t > k]) // 2]; _Qs = snaps[0][_tc]; _cl = clean_at[_tc]
        _sg = next(s for s in segs if s['t1'] > k + 10)
        v = _sg['v'] ^ (_Qs[_cl[3]] & _Qs[_cl[-2]]) ^ (_Qs[_cl[5]] & _Qs[_cl[-4]])
        print('CONTROL planted at t=%d (segment q%d t1=%d)' % (_tc, _sg['q'], _sg['t1']), flush=True)
    Lrows = [ALL]
    for s in segs:
        lo = max(s['t1'], k) + 1; hi = s['t2']
        if any(depth[tt] == 0 for tt in range(lo, min(hi, lo + 4000) + 1)): Lrows.append(s['v'])
    R, piv = rref(np.stack(Lrows))
    T = tables(functionals(R, piv))
    sv = sigs(T, v[None, :])[0]
    if not sv.any():
        print('debt %d: already in the multi-cut LINEAR span (dim %d)' % (k, len(piv)), flush=True)
        results.append(dict(k=k, kind='linear')); continue
    cache = {}; hits = []; tested = 0
    for t in cand:
        if t <= k: continue
        Qs = snaps[0][t]; cl = clean_at[t]
        if len(cl) < 2: continue
        hw = {w: hashlib.blake2b(Qs[w].tobytes(), digest_size=8).digest() for w in cl}
        need = []; keys = []
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                a, b = cl[i], cl[j]
                key = (hw[a], hw[b]) if hw[a] < hw[b] else (hw[b], hw[a])
                keys.append(key)
                if key not in cache: need.append((key, a, b))
        if need:
            M = np.stack([Qs[a] & Qs[b] for (_, a, b) in need])
            for (key, _, _), sg in zip(need, sigs(T, M)): cache[key] = sg
        Y = np.stack([cache[kk] for kk in dict.fromkeys(keys)])
        tested += 1
        if member(Y, sv.copy()):
            hits.append(t)
            if len(hits) <= 3: print('   HIT debt %d at t=%d' % (k, t), flush=True)
    print('debt %d (q%d): linear dim %d, times tested %d, hits %d  [%.0fs]' % (k, q, len(piv), tested, len(hits), time.time() - t0), flush=True)
    results.append(dict(k=k, kind='quad', tested=tested, hits=hits[:50]))
json.dump(results, open('tspan/quadsig_%s.json' % hashlib.md5(sys.argv[1].encode()).hexdigest()[:8], 'w'))
print('DONE', len(results))
