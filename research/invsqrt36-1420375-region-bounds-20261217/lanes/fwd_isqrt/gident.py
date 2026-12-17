# gident.py -- identify block G (2783..3514) quotient digits against floor(L*2^a/D) using the circuit's own root
import sys, os
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
from invsim import _MODS
C = fsim.load()
rng = np.random.default_rng(5)
xs = np.unique(np.concatenate([np.arange(4, 1200), rng.integers(4, fsim.NX + 1, 30000)]))
ROOTW = [('r2', 1, 0), ('r3', 14, 0), ('r4', 15, 0), ('r5', 18, 0), ('r6', 34, 0), ('r7', 16, 0), ('r8', 35, 0), ('r9', 8, 0),
         ('r10', 20, 1), ('r11', 12, 1), ('r12', 33, 1), ('r13', 10, 1), ('r14', 5, 1), ('r15', 6, 1), ('r16', 11, 1), ('r17', 2, 1),
         ('r18', 19, 1), ('r19', 4, 1), ('r20', 3, 1), ('r21', 0, 1), ('r22', 32, 1), ('r23', 22, 1), ('r24', 31, 1), ('r25', 25, 1), ('r26', 29, 1)]
st = fsim.init_sample(C, xs); fsim.run_sample(C, st, 0, 2783)
root = np.full(len(xs), 1 << 25, dtype=np.int64)
for nm, q, c in ROOTW:
    j = int(nm[1:]); root |= ((st[q].astype(np.int64) ^ c) << (26 - j))
D = root >> 18; L = root & ((1 << 18) - 1)
cand = {}
for a in range(-4, 8):
    Qd = (L << a) // D if a >= 0 else (L >> (-a)) // D
    for b in range(0, 14):
        pl = ((Qd >> b) & 1).astype(np.uint8)
        if pl.min() != pl.max():
            cand.setdefault(pl.tobytes(), 'Q[a=%d]bit%d' % (a, b)); cand.setdefault((pl ^ 1).tobytes(), '~Q[a=%d]bit%d' % (a, b))
print('L/D range: min %d max %d ; L>>9 vs D: frac(L>>9 >= D) = %.4f' % ((L // D).min(), (L // D).max(), ((L >> 9) >= D).mean()))
def on_op(k, s):
    nm = C.ops[k][1]
    if nm in _MODS:
        for i in _MODS[nm]:
            q = C.ops[k][2][i]; v = cand.get(s[q].tobytes())
            if v: print(k, 'q%d' % q, v)
fsim.run_sample(C, st, 2783, 3900, on_op=on_op)
