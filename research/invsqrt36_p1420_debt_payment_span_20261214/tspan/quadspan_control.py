# Combined test: is a top-level HMR debt v payable by Clifford gates only, as
#   v = (Z-terms on clean wire values at any top-level times after k)  [multi-cut linear span L]
#     + (CZ-terms between clean wires at ONE top-level time t > k)     [quadratic span Q_t]
# on a sample, for every candidate time t (subsampled at nonlinear boundaries).
# Hits are only leads: they must pass the full-domain CEGAR check before any circuit is built.
import sys, json, time, hashlib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
from heavy import heavy

C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
targets = [int(a) for a in sys.argv[1].split(',')]
STEP = int(sys.argv[2]) if len(sys.argv) > 2 else 3
NS = int(sys.argv[3]) if len(sys.argv) > 3 else 4096

def sample(NS, seed=4242):
    rng = np.random.default_rng(seed)
    xs = np.concatenate([np.arange(1, 1025), rng.choice(np.arange(1025, S.NX + 1), NS - 1024, replace=False)])
    return np.sort(xs).astype(np.uint64)

def snap_run(xs, seed, times):
    """state of all wires right BEFORE each op index in `times` (only depth-0 points are requested)."""
    NW = len(xs) // 64; ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
    r = np.random.default_rng(seed)
    Q = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg): Q[q] = pack((xs >> np.uint64(i)) & np.uint64(1))
    B = np.zeros(C.nb + 8, bool); stack = []; cur = True; out = {}; ts = set(times)
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if k in ts: out[k] = Q.copy()
        if name == 'PUSH_CONDITION': stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION': cur = stack.pop(); continue
        if not (cur and (cond < 0 or bool(B[cond]))): continue
        if name == 'HMR': Q[a[0]] = 0; B[bb[0]] = bool(r.integers(2)) if seed else False
        elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
        elif name == 'BIT_STORE0': B[bb[0]] = False
        elif name == 'BIT_STORE1': B[bb[0]] = True
        elif name == 'X': Q[a[0]] ^= ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX': Q[a[2]] ^= Q[a[0]] & Q[a[1]]
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]; Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name == 'R': Q[a[0]] = 0
    if len(ops) in ts: out[len(ops)] = Q.copy()
    return out

def rref_reduce_batch(rows, piv_w, piv_b, Y):
    """reduce every row of Y (m x NW) against an RREF basis (rows, pivots)."""
    for i in range(len(piv_w)):
        sel = ((Y[:, piv_w[i]] >> piv_b[i]) & np.uint64(1)).astype(bool)
        if sel.any(): Y[sel] ^= rows[i]
    return Y

def in_span(Y, v):
    """vectorised Gauss-Jordan over GF(2): is v in rowspan(Y)?  returns (bool, combination as python int)."""
    m, W = Y.shape; E = (m + 63) // 64
    A = np.zeros((m, W + E), np.uint64); A[:, :W] = Y
    idx = np.arange(m); A[idx, W + idx // 64] = np.left_shift(np.uint64(1), (idx % 64).astype(np.uint64))
    piv = []
    for i in range(m):
        nz = np.flatnonzero(A[i, :W])
        if len(nz) == 0: continue
        w = int(nz[0]); x = int(A[i, w]); b = (x & -x).bit_length() - 1
        col = ((A[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool); col[i] = False
        if col.any(): A[col] ^= A[i]
        piv.append((i, w, b))
    vv = np.concatenate([v, np.zeros(E, np.uint64)])
    for (i, w, b) in piv:
        if (int(vv[w]) >> b) & 1: vv ^= A[i]
    if vv[:W].any(): return False, 0
    c = 0
    for e in range(E): c |= int(vv[W + e]) << (64 * e)
    return True, c

xs = sample(NS); NW = len(xs) // 64
t0 = time.time()
with heavy('quadspan'):
    segs, debts, depth = clean_segments(C, xs)
    nonlin = [k for k, o in enumerate(ops) if o[1] in ('CCX', 'CSWAP', 'HMR', 'R') and depth[k] == 0]
    cand_times_all = sorted(set(k + 1 for k in nonlin if depth[k + 1] == 0))
    tmin = min(targets)
    cand = [t for t in cand_times_all if t > tmin][::STEP]
    snaps = [snap_run(xs, s, cand) for s in (0, 11, 22)]
print('setup %.0fs, candidate times %d' % (time.time() - t0, len(cand)), flush=True)
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
results = []
for k in targets:
    if k not in debts:
        print('debt', k, 'not clean/top-level on sample'); continue
    q, v = debts[k]
    _tc = [t for t in cand if t > k][4]
    _Qs = snaps[0][_tc]
    _cl = [w for w in range(NQ) if _Qs[w].any() and all(np.array_equal(_Qs[w], sn[_tc][w]) for sn in snaps[1:])]
    v = segs[len(segs)//2]['v'] ^ (_Qs[_cl[3]] & _Qs[_cl[-2]]) ^ (_Qs[_cl[5]] & _Qs[_cl[-4]])
    print('CONTROL target built at t=%d from wires %s' % (_tc, (_cl[3], _cl[-2], _cl[5], _cl[-4])))
    B = Basis(NW); B.add(ALL, 0)
    for s in segs:
        lo = max(s['t1'], k) + 1; hi = s['t2']
        if any(depth[t] == 0 for t in range(lo, min(hi, lo + 4000) + 1)):
            B.add(s['v'], 1)
    rows = B.rows; pw = np.array([p[0] for p in B.piv]); pb = np.array([p[1] for p in B.piv], np.uint64)
    vr = rref_reduce_batch(rows, pw, pb, v[None, :].copy())[0]
    if not vr.any():
        print('debt', k, 'already in multi-cut LINEAR span (dim %d)' % len(B.piv)); results.append((k, 'linear', None)); continue
    cache = {}; hits = []; tested = 0
    for t in cand:
        if t <= k: continue
        Qs = snaps[0][t]
        clean = [w for w in range(NQ) if Qs[w].any() and all(np.array_equal(Qs[w], sn[t][w]) for sn in snaps[1:])]
        keys = []; Y = []
        hw = {w: hashlib.blake2b(Qs[w].tobytes(), digest_size=8).digest() for w in clean}
        for i in range(len(clean)):
            for j in range(i + 1, len(clean)):
                a, b = clean[i], clean[j]
                key = (hw[a], hw[b]) if hw[a] < hw[b] else (hw[b], hw[a])
                if key not in cache:
                    cache[key] = rref_reduce_batch(rows, pw, pb, (Qs[a] & Qs[b])[None, :].copy())[0]
                Y.append(cache[key]); keys.append((a, b))
        if not Y: continue
        Y = np.stack(Y); nzr = Y.any(axis=1); Y = Y[nzr]; keys = [kk for kk, z in zip(keys, nzr) if z]
        ok, comb = in_span(Y, vr); tested += 1
        if ok:
            pairs = [keys[i] for i in range(len(keys)) if (comb >> i) & 1]
            hits.append((t, pairs))
            if len(hits) <= 3: print('   HIT debt %d at t=%d with %d CZ pairs' % (k, t, len(pairs)), flush=True)
    print('debt %d (wire q%d): linear dim %d, tested %d times, hits %d  [%.0fs]' % (k, q, len(B.piv), tested, len(hits), time.time() - t0), flush=True)
    results.append((k, 'quad', [(t, p) for t, p in hits[:20]]))
json.dump(results, open('tspan/quadspan_control_%s.json' % hashlib.md5(sys.argv[1].encode()).hexdigest()[:8], 'w'))
print('DONE', [(r[0], r[1], (len(r[2]) if r[2] else 0)) for r in results])
