"""Width probe for SYNTHESIS.md (read-only on the KMB, prints only).
q13, q17 (x-register) and q28 are untouched by EVERY op (all branches) in (926, 9084); the lead's evict/determined
runs only tested scratch values.  For the state just BEFORE op t, report for wire sets D:
   r_D = max number of inputs sharing one value of the OTHER wires  (=1 <=> D determined by the others;
         a lossless d -> d-1 re-encoding of D needs r_D <= 2^(d-1)).
Also: unconditional joint range of {q13,q17,q28}, and which wires are functions of L = floor(log2 x) only."""
import sys, time
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy
KMB = 'C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
C = S.load(KMB)
# hook after op k  == state before op k+1 (ops 926, 9083, 48262, 48263 are unconditional CX/HMR/SWAP/CCX)
t0 = time.time()
with heavy('synth-xwire'):
    snaps = S.replay(C, outcomes=None, snap_ops=(927, 9084, 48263, 48264))['snaps']   # state BEFORE each op
    print('replay done %.0fs, snapshots before ops %s' % (time.time() - t0, sorted(snaps)), flush=True)
    x = np.arange(1, S.NX + 1, dtype=np.int64)
    L = np.floor(np.log2(x)).astype(np.int64)
    cntL = np.bincount(L, minlength=22)
    for t in sorted(snaps):
        Q = snaps.pop(t)
        full = np.zeros(S.NX, dtype=np.uint64)
        lonly = []
        for j in range(C.nq):
            u = S.unpack(Q[j]).astype(np.uint8)
            full |= u.astype(np.uint64) << np.uint64(j)
            sL = np.bincount(L, weights=u, minlength=22)
            if np.all((sL == 0) | (sL == cntL)):
                lonly.append('q%d:%s' % (j, ''.join('1' if a == c else '0' for a, c in zip(sL, cntL))))
        del Q
        nd = len(np.unique(full))
        print('\n== state before op %d: distinct 36-wire states %d (NX %d)' % (t, nd, S.NX), flush=True)
        print('   wires that are functions of L only (value for L=0..21):', lonly if lonly else 'none', flush=True)
        def r_of(ws):
            m = np.uint64(0)
            for w in ws: m |= np.uint64(1) << np.uint64(w)
            k2 = full & ~m
            _, cnt = np.unique(k2, return_counts=True)
            return int(cnt.max()), int(S.NX - len(cnt))
        trip = (full >> np.uint64(13)) & np.uint64(1) | ((full >> np.uint64(17)) & np.uint64(1)) << np.uint64(1) | ((full >> np.uint64(28)) & np.uint64(1)) << np.uint64(2)
        vals, cnt = np.unique(trip, return_counts=True)
        print('   joint values of (q13,q17,q28) [bit0=q13]: %s' % dict(zip([int(v) for v in vals], [int(c) for c in cnt])), flush=True)
        sets = [(13,), (17,), (28,), (13, 17), (13, 28), (17, 28), (13, 17, 28)]
        for ws in sets:
            r, nclash = r_of(ws)
            d = len(ws)
            print('   D=%-12s r_D=%-4d clashing=%-8d determined=%s  (d->d-1 re-encoding possible: %s)' % (
                ','.join('q%d' % w for w in ws), r, nclash, r == 1, r <= 2 ** (d - 1)), flush=True)
        if t == 9084:
            det = []
            for j in range(C.nq):
                r, nclash = r_of((j,))
                det.append((j, r, nclash))
            print('   single-wire r at op 9084 (wire:r/clashing):', ' '.join('q%d:%d/%d' % d for d in det), flush=True)
        del full
print('total %.0fs' % (time.time() - t0), flush=True)
