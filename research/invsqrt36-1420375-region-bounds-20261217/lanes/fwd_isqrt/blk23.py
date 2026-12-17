# blk23.py -- exact function of block [A,B) on the wires it touches, over ALL reachable input patterns (all x).
import sys, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np, fsim
import invsim as S
from heavy import heavy
A = int(sys.argv[1]) if len(sys.argv) > 1 else 820
B = int(sys.argv[2]) if len(sys.argv) > 2 else 881
C = fsim.load()
touched = sorted(set(q for k in range(A, B) for q in C.ops[k][2]))
with heavy('fwd_isqrt blk23'):
    Q, _ = fsim.run_full(C, 0, A)
    Qin = {q: S.unpack(Q[q]) for q in touched}
    Q2, _ = fsim.run_full(C, A, B, Q=Q)
    Qout = {q: S.unpack(Q2[q]) for q in touched}
NX = len(Qin[touched[0]])
key_in = np.zeros(NX, dtype=np.int64); key_out = np.zeros(NX, dtype=np.int64)
for i, q in enumerate(touched):
    key_in |= Qin[q].astype(np.int64) << i
    key_out |= Qout[q].astype(np.int64) << i
u, inv = np.unique(key_in, return_inverse=True)
print('block', A, B, 'touched', touched, 'distinct input patterns', len(u))
# consistency: output depends only on touched-wire input pattern
outs = {}
bad = 0
for idx in range(len(u)):
    sel = np.nonzero(inv == idx)[0]
    vals = np.unique(key_out[sel])
    if len(vals) != 1: bad += 1
    outs[int(u[idx])] = int(vals[0])
print('inconsistent patterns', bad)
xs_small = [0, 1, 2]   # lanes for x=1,2,3
for l in xs_small:
    print('x=%d in pattern %s' % (l + 1, format(int(key_in[l]), '0%db' % len(touched))[::-1]))
cnt = {int(a): int(c) for a, c in zip(u, np.bincount(inv))}
json.dump(dict(A=A, B=B, touched=touched, table={str(k): v for k, v in outs.items()}, count={str(k): c for k, c in cnt.items()}),
          open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/blk_%d_%d.json' % (A, B), 'w'))
changed = [q for i, q in enumerate(touched) if any(((k >> i) & 1) != ((v >> i) & 1) for k, v in outs.items())]
print('changed wires', changed)
