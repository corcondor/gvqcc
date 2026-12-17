# obs1.py -- observability of each forward paid op in [A,B) w.r.t. the block output state at op END (all x, bit level).
# For each CCX/CSWAP k in [A,B): replay [A,END) with op k removed, compare every wire at END with the reference.
# Prints the number of x whose END state differs (0 => op k unobservable at the bit level up to END).
import sys, time, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np, fsim
import invsim as S
from heavy import heavy

A = int(sys.argv[1]); B = int(sys.argv[2]); END = int(sys.argv[3])
out = {}
t0 = time.time()
with heavy('fwd_isqrt obs1 %d-%d' % (A, B)):
    C = fsim.load()
    Q0, _ = fsim.run_full(C, 0, A)
    Qref, _ = fsim.run_full(C, A, END, Q=Q0.copy())
    ops = C.ops
    paid = [k for k in range(A, B) if ops[k][1] in ('CCX', 'CSWAP')]
    last = S.pack(np.ones(S.NX, dtype=np.uint8))[-1]
    for k in paid:
        saved = ops[k]
        C.ops = list(ops)
        C.ops[k] = (saved[0], 'X', (), (), 0, None)     # cond=0 -> never executed (all-zero outcomes branch)
        Q, _ = fsim.run_full(C, A, END, Q=Q0.copy())
        C.ops = ops
        diff = np.zeros(S.W, dtype=np.uint64)
        for q in range(C.nq):
            diff |= (Q[q] ^ Qref[q])
        diff[-1] &= last
        nd = int(np.bitwise_count(diff).sum())
        out[k] = nd
        print(k, saved[1], saved[2], nd, flush=True)
json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/obs1_%d_%d_%d.json' % (A, B, END), 'w'))
print('%.1fs' % (time.time() - t0))
