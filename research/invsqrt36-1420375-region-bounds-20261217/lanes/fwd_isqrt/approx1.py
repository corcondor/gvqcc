# approx1.py -- after op A, report wires that approximately equal root bits r_j of the exact extended isqrt (NP pairs)
import sys, os
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
from invsim import _MODS
A = int(sys.argv[1]); B = int(sys.argv[2]); XMIN = int(os.environ.get('XMIN', '4'))
C = fsim.load()
rng = np.random.default_rng(5)
xs = np.unique(np.concatenate([np.arange(XMIN, 1200), rng.integers(XMIN, fsim.NX + 1, 30000)]))
n = len(xs); qd = fsim.quantities(xs); N = qd['N']
NP = 30
NN = N.astype(object) << (2 * (NP - 11))
# exact integer root of NN (object ints)
import math
roots = np.array([math.isqrt(int(v)) for v in NN], dtype=object)
cand = {}
for j in range(2, NP + 1):
    rj = np.array([(int(r) >> (NP - j)) & 1 for r in roots], dtype=np.uint8)
    cand['r%d' % j] = rj
st = fsim.init_sample(C, xs); fsim.run_sample(C, st, 0, A)
def on_op(kk, s):
    ln, name, qa, bb, cond, nn = C.ops[kk]
    if name in _MODS:
        for i in _MODS[name]:
            q = qa[i]; v = s[q]
            best = None
            for nm, pl in cand.items():
                a = (v == pl).mean()
                if a > 0.98 or a < 0.02:
                    if best is None or abs(a - 0.5) > abs(best[1] - 0.5):
                        best = (nm, a)
            if best:
                print('%d %s -> q%d ~ %s%s agree %.5f' % (kk, name, q, '' if best[1] > 0.5 else '~', best[0], max(best[1], 1 - best[1])))
fsim.run_sample(C, st, A, B, on_op=on_op)
