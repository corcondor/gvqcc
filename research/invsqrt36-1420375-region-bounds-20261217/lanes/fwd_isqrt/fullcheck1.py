# fullcheck1.py -- full-domain (all 3,133,452 x) exactness of the forward root bits and the residual window.
import sys, time, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np, fsim
import invsim as S
from heavy import heavy

ROOTW = [('r2', 1, 0), ('r3', 14, 0), ('r4', 15, 0), ('r5', 18, 0), ('r6', 34, 0), ('r7', 16, 0), ('r8', 35, 0), ('r9', 8, 0),
         ('r10', 20, 1), ('r11', 12, 1), ('r12', 33, 1), ('r13', 10, 1), ('r14', 5, 1), ('r15', 6, 1), ('r16', 11, 1), ('r17', 2, 1),
         ('r18', 19, 1), ('r19', 4, 1), ('r20', 3, 1), ('r21', 0, 1), ('r22', 32, 1), ('r23', 22, 1), ('r24', 31, 1), ('r25', 25, 1),
         ('r26', 29, 1)]
t0 = time.time()
with heavy('fwd_isqrt fullcheck1'):
    C = fsim.load()
    Q, sn = fsim.run_full(C, 0, 2783, snaps=[1789])
    xs = np.arange(1, S.NX + 1, dtype=np.int64)
    qd = fsim.quantities(xs)
    N = qd['N']
    M = N << 30                                  # < 2^52
    r = np.floor(np.sqrt(M.astype(np.float64))).astype(np.int64)
    r = np.where(r * r > M, r - 1, r); r = np.where((r + 1) * (r + 1) <= M, r + 1, r)
    assert ((r * r <= M) & ((r + 1) * (r + 1) > M)).all()
    small = xs <= 3
    out = {}
    got_root = np.zeros(S.NX, dtype=np.int64)
    for nm, q, c in ROOTW:
        j = int(nm[1:])
        ex = ((r >> (26 - j)) & 1).astype(np.uint8)
        g = S.unpack(Q[q]) ^ c
        got_root |= (g.astype(np.int64) << (26 - j))
        bad = (g != ex)
        out[nm] = dict(wire=q, compl=c, mism_xge4=int((bad & ~small).sum()), mism_small=int((bad & small).sum()))
    got_root |= (1 << 25)
    d = got_root - r
    big = ~small
    out['root_diff_xge4'] = dict(min=int(d[big].min()), max=int(d[big].max()), hist={int(v): int(c) for v, c in zip(*np.unique(d[big], return_counts=True))})
    out['root_small'] = {int(x): [int(got_root[x - 1]), int(r[x - 1])] for x in (1, 2, 3)}
    # the k register / other live wires at 2783
    live = [q for q in range(C.nq) if S.unpack(Q[q]).any()]
    out['live_wires_2783'] = live
    np.save('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/got_root_2783.npy', got_root)
print(json.dumps(out, indent=1))
print('%.1fs' % (time.time() - t0))
