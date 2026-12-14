# Generalized value-retention scan.  For every executed Toffoli-class op k, is its nonlinear function
#   CCX: a&b   CSWAP: c&(a^b)   CCZ: any of ab, ac, bc
# equal, modulo span(wire values at k, 1), to a value h that sat on some wire earlier inside the current
# "non-full-width" window (so h can be copied into a free wire by CX and kept until k)?  Then op k becomes Clifford
# (CX / CZ) and the copy is erased right after k by HMR with a Clifford (CZ/Z) fix:  -1 paid (x p for conditional).
import sys, json, time, hashlib
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
rng = np.random.default_rng(7)
xs = np.unique(np.concatenate([np.arange(1, 2049), rng.choice(np.arange(2049, S.NX + 1), 8192 - 2048, replace=False)]))
N = len(xs); NW = N // 64
assert N == 8192
def init_state():
    Sm = np.zeros((NQ, NW), np.uint64)
    for i, q in enumerate(C.xreg):
        bits = ((xs >> i) & 1).astype(np.uint8)
        Sm[q] = np.packbits(bits, bitorder='little').view(np.uint64)
    return Sm
ONES = np.full(NW, S.ALL)
MODS = {'X': (0,), 'CX': (1,), 'CCX': (2,), 'CSWAP': (1, 2), 'SWAP': (0, 1), 'HMR': (0,), 'R': (0,)}
TOF = ('CCX', 'CCZ', 'CSWAP')

def sample_replay(outcomes):
    """returns: exec flags, list of value records (k, q, vec) [k=-1 for initial], per-Toffoli function vectors"""
    hm = {k: i for i, k in enumerate(C.hmr)}
    Sm = init_state(); B = np.zeros(C.nb + 8, bool); cur = True; stack = []
    ex = np.zeros(len(ops), np.uint8)
    vals = [(-1, q, Sm[q].copy()) for q in range(NQ)]
    tof = {}
    snap_at = {}
    for k, (ln, name, a, bb, cond, n) in enumerate(ops):
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(B[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        if not (cur and (cond < 0 or B[cond])):
            continue
        ex[k] = 1
        if name in TOF:
            if name == 'CCX':
                fs = [Sm[a[0]] & Sm[a[1]]]
            elif name == 'CSWAP':
                fs = [Sm[a[0]] & (Sm[a[1]] ^ Sm[a[2]])]
            else:
                fs = [Sm[a[0]] & Sm[a[1]], Sm[a[0]] & Sm[a[2]], Sm[a[1]] & Sm[a[2]]]
            tof[k] = (fs, Sm.copy())
        if name == 'X': Sm[a[0]] ^= S.ALL
        elif name == 'CX': Sm[a[1]] ^= Sm[a[0]]
        elif name == 'CCX': Sm[a[2]] ^= Sm[a[0]] & Sm[a[1]]
        elif name == 'CSWAP':
            d = (Sm[a[1]] ^ Sm[a[2]]) & Sm[a[0]]; Sm[a[1]] ^= d; Sm[a[2]] ^= d
        elif name == 'SWAP':
            t = Sm[a[0]].copy(); Sm[a[0]] = Sm[a[1]]; Sm[a[1]] = t
        elif name in ('HMR', 'R'):
            Sm[a[0]] = 0
            if name == 'HMR': B[bb[0]] = bool(0 if outcomes is None else outcomes[hm[k]])
        elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
        elif name == 'BIT_STORE0': B[bb[0]] = False
        elif name == 'BIT_STORE1': B[bb[0]] = True
        if name in MODS:
            for i in MODS[name]:
                vals.append((k, a[i], Sm[a[i]].copy()))
    return ex, vals, tof

def full_liveness(outcomes):
    """occupancy per op (exact over all x, padding masked): occ[k] = live wires during op k"""
    lastmask = np.uint64((1 << (S.NX - 64 * (S.W - 1))) - 1)
    live = np.zeros(NQ, bool)
    Q0 = S.x_planes(NQ, C.xreg)
    for q in range(NQ):
        live[q] = Q0[q].any()
    Lb = np.zeros(len(ops) + 1, np.int16)
    cnt = [int(live.sum())]
    state = {'live': live, 'n': int(live.sum())}
    events = {}
    def hook(k, qs, Q):
        for q in qs:
            pl = Q[q]
            nz = bool(pl[:-1].any()) or bool(pl[-1] & lastmask)
            if nz != state['live'][q]:
                state['live'][q] = nz; state['n'] += 1 if nz else -1
        events[k] = state['n']
    S.replay(C, outcomes=outcomes, hook=hook)
    occ = np.zeros(len(ops), np.int16)
    n = cnt[0]; prev = n
    for k in range(len(ops)):
        after = events.get(k, prev)
        occ[k] = max(prev, after)
        prev = after
    return occ

def echelon(vecs):
    """GF(2) echelon basis: list of (wordidx, bitmask, vec)"""
    basis = []
    for v in vecs:
        v = v.copy()
        for (w, m, b) in basis:
            if v[w] & m: v ^= b
        nz = np.flatnonzero(v)
        if len(nz) == 0: continue
        w = int(nz[0]); x = int(v[w]); m = np.uint64(x & -x)
        basis.append((w, m, v))
    return basis
def reduce_rows(H, basis):
    H = H.copy()
    for (w, m, b) in basis:
        sel = (H[:, w] & m) != 0
        if sel.any(): H[sel] ^= b
    return H

out = {}
branches = [('zero', None), ('ones', np.ones(len(C.hmr), np.uint8)), ('rand1', S.rand_outcomes(C, 101))]
for bname, outc in branches:
    t0 = time.time()
    with heavy('retain'):
        occ = full_liveness(outc)
    ex, vals, tof = sample_replay(outc)
    print(branch := bname, 'replays %.0fs; executed toffoli-class %d; value records %d; full-width ops %d' % (time.time() - t0, len(tof), len(vals), int((occ >= 36).sum())), flush=True)
    # value presence intervals
    nextmod = {}
    recs = []   # (c, d, q, vec)
    lastrec = {}
    for idx, (k, q, v) in enumerate(vals):
        if q in lastrec:
            j = lastrec[q]; c, _, qq, vv = recs[j]; recs[j] = (c, k, qq, vv)
        recs.append((k, 10 ** 9, q, v)); lastrec[q] = len(recs) - 1
    cs = np.array([r[0] for r in recs]); ds = np.array([r[1] for r in recs])
    VEC = np.stack([r[3] for r in recs])
    full = np.flatnonzero(occ >= 36)
    hits = []; affine = []
    for k in sorted(tof):
        fs, Sm = tof[k]
        # last full-width op strictly before k (retained copy must exist on (w, k])
        p = np.searchsorted(full, k) - 1
        w = int(full[p]) if p >= 0 else -1
        if occ[k] >= 36:
            continue          # no room for a retained copy during op k itself
        basis = echelon([ONES] + [Sm[q] for q in range(NQ)])
        R = reduce_rows(np.stack(fs), basis)
        if any(not R[i].any() for i in range(len(fs))):
            affine.append(k); continue
        sel = np.flatnonzero((ds > w + 1) & (cs < k) & (ds <= k))
        if len(sel) == 0: continue
        sel = sel[-6000:]
        Hr = reduce_rows(VEC[sel], basis)
        hv = {}
        for j, row in zip(sel, Hr):
            if row.any(): hv.setdefault(row.tobytes(), []).append(int(j))
        for i in range(len(fs)):
            m = hv.get(R[i].tobytes())
            if m:
                j = m[-1]
                hits.append(dict(k=k, op=ops[k][1], args=ops[k][2], cond=ops[k][4], which=i, src_wire=recs[j][2], src_created=int(recs[j][0]), src_gone=int(recs[j][1]), window_start=w + 1, n_alt=len(m)))
    print('  %s: affine-redundant toffolis %s' % (bname, affine), flush=True)
    print('  %s: retention hits %d' % (bname, len(hits)), flush=True)
    for h in hits[:60]:
        print('   ', h, flush=True)
    out[bname] = dict(affine=affine, hits=hits)
    del vals, tof, VEC, recs
json.dump(out, open('retain/retain_hits.json', 'w'), indent=1)
