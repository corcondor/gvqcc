# Cheaper-payment test: can a top-level HMR debt v be paid with ONE or TWO classically controlled CCZ at a time t
# (0.5 expected paid each) plus free Clifford terms (Z at clean segment times after k, CZ at time t)?
#   v + sum_{<=2 triples} W_a W_b W_c (t)  in  span( L  +  Q_t )
# Membership for all 7,140 triples (and all pairs of triples) is decided with K=64 random linear functionals that
# vanish on V = L + Q_t (exact up to a 2^-64 false-positive rate per candidate; hits are re-checked on the full domain).
import sys, json, time, hashlib, itertools
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
from heavy import heavy
import quadspan_lib as QL

C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
targets = [int(a) for a in sys.argv[1].split(',')]
STEP = int(sys.argv[2]) if len(sys.argv) > 2 else 2
NS = 4096
rng = np.random.default_rng(99)

def rref(rows_in):
    """Gauss-Jordan RREF of packed rows; returns (rows, pivot words, pivot bits)."""
    A = rows_in.copy(); m = A.shape[0]; piv = []; keep = []
    for i in range(m):
        nz = np.flatnonzero(A[i])
        if len(nz) == 0: continue
        w = int(nz[0]); x = int(A[i, w]); b = (x & -x).bit_length() - 1
        col = ((A[:, w] >> np.uint64(b)) & np.uint64(1)).astype(bool); col[i] = False
        if col.any(): A[col] ^= A[i]
        piv.append((w, b)); keep.append(i)
    return A[keep], piv

def functionals(R, piv, K=64):
    """K random functionals vanishing on rowspan(R) (R in RREF): Phi[j] = 64-bit word, bit k = phi_k(e_j)."""
    Sbits = R.shape[1] * 64
    Phi = rng.integers(0, 2**63, size=Sbits, dtype=np.uint64) ^ (rng.integers(0, 2, size=Sbits, dtype=np.uint64) << np.uint64(63))
    pidx = np.array([w * 64 + b for (w, b) in piv])
    Phi[pidx] = 0
    bits = np.unpackbits(R.view(np.uint8), axis=1, bitorder='little').astype(bool)   # rows x Sbits
    for i in range(R.shape[0]):
        sel = bits[i].copy(); sel[pidx[i]] = False
        Phi[pidx[i]] = np.bitwise_xor.reduce(Phi[sel]) if sel.any() else np.uint64(0)
    return Phi

def sig_tables(Phi):
    nbytes = len(Phi) // 8
    T = np.zeros((nbytes, 256), np.uint64)
    P = Phi.reshape(nbytes, 8)
    for bit in range(8):
        mask = ((np.arange(256) >> bit) & 1).astype(bool)
        T[:, mask] ^= P[:, bit][:, None]
    return T

def sigs(T, M):
    """M: (n x NW) packed vectors -> (n,) uint64 signatures."""
    Bv = M.view(np.uint8)                                 # n x nbytes
    G = T[np.arange(T.shape[0])[None, :], Bv]             # n x nbytes
    return np.bitwise_xor.reduce(G, axis=1)

xs = QL.sample(NS); NW = len(xs) // 64
t0 = time.time()
with heavy('quadcubic'):
    segs, debts, depth = clean_segments(C, xs)
    nonlin = [k for k, o in enumerate(ops) if o[1] in ('CCX', 'CSWAP', 'HMR', 'R') and depth[k] == 0]
    cand_all = sorted(set(k + 1 for k in nonlin if depth[k + 1] == 0))
    cand = [t for t in cand_all if t > min(targets)][::STEP]
    snaps = [QL.snap_run(C, xs, s, cand) for s in (0, 11, 22)]
print('setup %.0fs, candidate times %d' % (time.time() - t0, len(cand)), flush=True)
ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
out = []
for k in targets:
    if k not in debts: print('debt', k, 'not clean'); continue
    q, v = debts[k]
    _tc = [t for t in cand if t > k][3]; _Qs = snaps[0][_tc]
    _cl = [w for w in range(NQ) if _Qs[w].any() and all(np.array_equal(_Qs[w], sn[_tc][w]) for sn in snaps[1:])]
    import os
    if os.environ.get('CTRL') == '1':
        v = segs[len(segs)//2]['v'] ^ (_Qs[_cl[2]] & _Qs[_cl[-3]]) ^ (_Qs[_cl[1]] & _Qs[_cl[4]] & _Qs[_cl[-1]])
    else:
        v = segs[len(segs)//2]['v'] ^ (_Qs[_cl[1]] & _Qs[_cl[4]] & _Qs[_cl[-1]]) ^ (_Qs[_cl[0]] & _Qs[_cl[3]] & _Qs[_cl[-2]])
    print('CONTROL planted at t=%d clean wires %s' % (_tc, _cl))
    Lrows = [ALL]
    for s in segs:
        lo = max(s['t1'], k) + 1; hi = s['t2']
        if any(depth[tt] == 0 for tt in range(lo, min(hi, lo + 4000) + 1)): Lrows.append(s['v'])
    LR, Lp = rref(np.stack(Lrows))
    hits1 = []; hits2 = []; tested = 0; cache = {}
    for t in cand:
        if t <= k: continue
        Qs = snaps[0][t]
        clean = [w for w in range(NQ) if Qs[w].any() and all(np.array_equal(Qs[w], sn[t][w]) for sn in snaps[1:])]
        if len(clean) < 3: continue
        hw = {w: hashlib.blake2b(Qs[w].tobytes(), digest_size=8).digest() for w in clean}
        Y = []
        for a, b in itertools.combinations(clean, 2):
            key = (hw[a], hw[b]) if hw[a] < hw[b] else (hw[b], hw[a])
            if key not in cache:
                y = (Qs[a] & Qs[b]).copy()
                for i, (w, bb) in enumerate(Lp):
                    if (int(y[w]) >> bb) & 1: y ^= LR[i]
                cache[key] = y
            Y.append(cache[key])
        Y = np.stack(Y); Y = Y[Y.any(axis=1)]
        if len(Y):
            R2, P2 = rref(Y)
            LRc = LR.copy()
            for r2, (w, bb) in zip(R2, P2):
                sel = ((LRc[:, w] >> np.uint64(bb)) & np.uint64(1)).astype(bool)
                if sel.any(): LRc[sel] ^= r2
            VR = np.vstack([LRc, R2]); Vp = list(Lp) + list(P2)
        else:
            VR, Vp = LR, list(Lp)
        Phi = functionals(VR, Vp); T = sig_tables(Phi)
        sv = sigs(T, v[None, :])[0]
        if sv == 0: continue          # already Clifford-payable (covered by quadspan)
        tri = list(itertools.combinations(clean, 3))
        M = np.stack([Qs[a] & Qs[b] & Qs[c] for a, b, c in tri])
        sg = sigs(T, M); tested += 1
        one = np.flatnonzero(sg == sv)
        for i in one[:3]: hits1.append((t, tri[i]))
        if len(one) and len(hits1) <= 3: print('   1-CCZ HIT debt %d t=%d triple %s' % (k, t, tri[one[0]]), flush=True)
        if not len(one):
            pos = {}
            for i, s_ in enumerate(sg.tolist()): pos.setdefault(s_, i)
            for i, s_ in enumerate(sg.tolist()):
                j = pos.get(s_ ^ int(sv))
                if j is not None and j != i:
                    hits2.append((t, tri[i], tri[j]))
                    if len(hits2) <= 3: print('   2-CCZ HIT debt %d t=%d triples %s %s' % (k, t, tri[i], tri[j]), flush=True)
                    break
    print('debt %d: tested %d times, 1-CCZ hits %d, 2-CCZ hits %d  [%.0fs]' % (k, tested, len(hits1), len(hits2), time.time() - t0), flush=True)
    out.append(dict(k=k, hits1=hits1[:20], hits2=hits2[:20]))
json.dump(out, open('tspan/quadcubic_control_%s.json' % hashlib.md5(sys.argv[1].encode()).hexdigest()[:8], 'w'))
print('DONE')
