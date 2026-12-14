# Is wire w in span{1, w_i, w_i w_j, w_i w_j w_k} of the other live wires at time t?  (sampled; positives re-checked)
import sys, itertools, time
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
T = [int(a) for a in sys.argv[1].split(',')]
W = [int(a) for a in sys.argv[2].split(',')]
deg = int(sys.argv[3]) if len(sys.argv) > 3 else 3
NS = int(sys.argv[4]) if len(sys.argv) > 4 else 12288
with heavy('cubspan'):
    r = S.replay(C, snap_ops=T)
rng = np.random.default_rng(5)
def gens(bits, oth, deg):
    names = ['1']; cols = [np.ones_like(bits[oth[0]])]
    for d in range(1, deg + 1):
        for comb in itertools.combinations(oth, d):
            v = bits[comb[0]].copy()
            for q in comb[1:]: v &= bits[q]
            names.append('*'.join('q%d' % q for q in comb)); cols.append(v)
    return names, cols
def solve(cols, target):
    # rows = generators, columns = samples; find whether target is in row space; return coefficient set
    n = len(cols)
    M = np.packbits(np.stack(cols, 0), axis=1, bitorder='little')          # n x NS/8 bytes
    M = np.ascontiguousarray(M).view(np.uint64)
    tv = np.packbits(target, bitorder='little').view(np.uint64).copy()
    # track combinations with an identity bit matrix packed
    E = np.zeros((n, (n + 63) // 64), dtype=np.uint64)
    E[np.arange(n), np.arange(n) // 64] = np.uint64(1) << (np.arange(n) % 64).astype(np.uint64)
    te = np.zeros((n + 63) // 64, dtype=np.uint64)
    used = np.zeros(n, bool)
    nw = M.shape[1]
    for w in range(nw):
        for b in range(64):
            m = np.uint64(1) << np.uint64(b)
            col = (M[:, w] & m) != 0
            cand = np.nonzero(col & ~used)[0]
            if len(cand) == 0: continue
            p = cand[0]; used[p] = True
            others = np.nonzero(col)[0]; others = others[others != p]
            if len(others):
                M[others] ^= M[p]; E[others] ^= E[p]
            if tv[w] & m:
                tv ^= M[p]; te ^= E[p]
    return (not tv.any()), te
for t in T:
    Qs = r['snaps'][t]
    live = [q for q in range(36) if Qs[q].any()]
    idx = np.sort(rng.choice(S.NX, NS, replace=False))
    full = {q: S.unpack(Qs[q]).astype(np.uint8) for q in live}
    bits = {q: full[q][idx] for q in live}
    for wq in W:
        if wq not in live: print('t', t, 'q%d not live' % wq); continue
        oth = [q for q in live if q != wq]
        t0 = time.time()
        names, cols = gens(bits, oth, deg)
        ok, te = solve(cols, bits[wq])
        sel = [names[i] for i in range(len(names)) if (int(te[i // 64]) >> (i % 64)) & 1]
        msg = 't %d q%d deg<=%d: %s  (gens %d, %.1fs)' % (t, wq, deg, ok, len(names), time.time() - t0)
        if ok:
            # verify on the full domain
            v = np.zeros(S.NX, np.uint8)
            for nm in sel:
                if nm == '1': v ^= 1; continue
                qs = [int(s[1:]) for s in nm.split('*')]
                u = full[qs[0]].copy()
                for q in qs[1:]: u &= full[q]
                v ^= u
            msg += '  full-domain check: %s, terms %d (cubic %d)' % (bool((v == full[wq]).all()), len(sel), sum(1 for s in sel if s.count('*') == 2))
        print(msg, flush=True)
