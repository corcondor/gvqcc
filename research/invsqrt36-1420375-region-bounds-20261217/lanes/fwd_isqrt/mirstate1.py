# mirstate1.py -- compare mirror-region states with forward normalization states (all x, zero outcome branch).
# For each mirror snapshot op, find for every forward snapshot (820, 790, 726, 640, 586, 208) how many of its nonzero
# wire planes appear (as identical planes, any wire) in the mirror snapshot.
import sys, time, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy

FW = [208, 586, 640, 726, 790, 820, 823, 1789]
MI = [19560, 19600, 19690, 19733, 19834, 19880, 19921, 19994, 20080, 20108, 20166, 20213, 20253, 20300, 20430, 20480, 20644]
t0 = time.time()
with heavy('fwd_isqrt mirstate1'):
    C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb')
    r = S.replay(C, outcomes=None, snap_ops=FW + MI[:-1])
    snaps = r['snaps']; snaps[20644] = r['Q_end']
    last = S.pack(np.ones(S.NX, dtype=np.uint8))[-1]
    rng = np.random.default_rng(1)
    R = rng.integers(1, 2 ** 63, size=S.W, dtype=np.uint64) | np.uint64(1)

    def h(pl):
        p = pl.copy(); p[-1] &= last
        return int((p * R).sum(dtype=np.uint64))
    H = {k: [h(snaps[k][q]) for q in range(C.nq)] for k in snaps}
    Z = h(np.zeros(S.W, dtype=np.uint64))
    ALLONE = h(np.full(S.W, S.ALL, dtype=np.uint64))
    out = {}
    for m in MI:
        hm = H[m]
        nz_m = [q for q in range(C.nq) if hm[q] != Z]
        row = {'nonzero_wires': nz_m}
        for f in FW:
            hf = H[f]
            nzf = [q for q in range(C.nq) if hf[q] != Z]
            found = {}
            for q in nzf:
                cands = [q2 for q2 in range(C.nq) if hm[q2] == hf[q]]
                if cands:
                    found[q] = cands[0]
            row['fw%d' % f] = '%d/%d' % (len(found), len(nzf))
            if len(found) >= len(nzf) - 2:
                row['fw%d_map' % f] = found
        out[m] = row
        print(m, json.dumps({k: v for k, v in row.items() if not k.endswith('_map')}), flush=True)
    json.dump({str(k): v for k, v in out.items()}, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/mirstate1.json', 'w'), indent=1)
print('%.1fs' % (time.time() - t0))
