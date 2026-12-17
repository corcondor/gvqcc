# Where does the phase change of a forward deletion come from?  Compare parent vs modified [0,8520) replays:
# per-wire difference fraction at snapshots, sign-plane (pi flips) vs Z_POW contribution to the phase change.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from heavy import heavy
import invsim as S
import evaltool as E

dels = [int(a) for a in sys.argv[1].split(',')]
SN = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [3990, 4511, 4935, 5500, 6000, 7000, 7436, 8519]
with heavy('fwd_tablemul diffstate'):
    C = S.load(E.PARENT)
    ops0 = C.ops[:E.CUT]
    r0 = S.replay(E.trunc(C, ops0), snap_ops=SN)
    ds = set(dels)
    ops1 = [o for k, o in enumerate(C.ops[:E.CUT]) if k not in ds]
    # map snapshot op indices to the shifted list
    SN1 = [k - sum(1 for d in dels if d < k) for k in SN]
    r1 = S.replay(E.trunc(C, ops1), snap_ops=SN1)
    for k, k1 in zip(SN, SN1):
        a = r0['snaps'][k]; b = r1['snaps'][k1]
        fr = []
        for q in range(C.nq):
            d = S.unpack(a[q] ^ b[q])
            if d.any():
                fr.append((q, round(float(d.mean()), 4)))
        print('op %d: wires differing %d : %s' % (k, len(fr), fr), flush=True)
    s0 = S.unpack(r0['sign']).astype(np.int64); s1 = S.unpack(r1['sign']).astype(np.int64)
    print('sign-plane differs on %d lanes; sign_const %d vs %d' % (int((s0 != s1).sum()), r0['sign_const'], r1['sign_const']))
    th0 = S.theta(r0); th1 = S.theta(r1)
    d = (th1 - th0).view(np.int64)
    dsign = (np.bitwise_xor(s1, s0).astype(np.uint64) << np.uint64(63))
    rest = (d.view(np.uint64) - dsign).view(np.int64)
    sx = np.nonzero(s1 != s0)[0] + 1
    print('x with pi flip:', sx[:20].tolist(), 'their d:', [int(d[i - 1]) for i in sx[:5]])
    ev = E.Evaluator.__new__(E.Evaluator)
    tg, tl = S.targets(); tol = tl.astype(np.float64)
    big = np.abs(d.astype(np.float64)) > 1e12
    print('lanes with |d|>1e12: %d ; x: %s' % (int(big.sum()), (np.nonzero(big)[0][:20] + 1).tolist()))
    sm = ~big
    print('max |d| over the rest: %.4g ; ratio max |d|/tol over rest: %.4g' % (float(np.abs(d[sm]).max()), float((np.abs(d[sm]) / tol[sm]).max())))
    nz = rest != 0
    print('total changed %d ; after removing pi-flips: changed %d, max|rest| %.4g, mean|rest| %.4g' % (
        int((d != 0).sum()), int(nz.sum()), float(np.abs(rest).max()), float(np.abs(rest[nz]).mean()) if nz.any() else 0))
    vals, cnt = np.unique(rest[nz], return_counts=True)
    o = np.argsort(-cnt)[:12]
    print('most common rest values:', [(int(vals[i]), int(cnt[i])) for i in o])
    xs = np.nonzero(nz)[0][:20] + 1
    print('first x with change:', xs.tolist())
