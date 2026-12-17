# forward <-> mirror anchors by wire-value set overlap (sampled traces, zero outcomes)
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from lib import *
Tf = Trace('all'); Tm = Trace('mir')
R = np.random.default_rng(7).integers(1, 2 ** 63, size=Tf.st0.shape[1], dtype=np.uint64) | np.uint64(1)
def hs(plane): return int((plane * R).sum(dtype=np.uint64))
def states(T, times):
    out = {}
    Q = T.st0.copy(); i = 0; times = sorted(times)
    for t in times:
        while i < len(T.mk) and T.mk[i] < t:
            Q[T.mw[i]] = T.mods[i]; i += 1
        out[t] = {hs(Q[q]) for q in range(Q.shape[0]) if Q[q].any()}
    return out
F0, F1, step = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
ftimes = list(range(F0, F1, step))
mtimes = list(range(8520, 20644, 10))
Sf = states(Tf, ftimes); Sm = states(Tm, mtimes)
for t in ftimes:
    best = max(mtimes, key=lambda u: (len(Sf[t] & Sm[u]), -u))
    sc = len(Sf[t] & Sm[best])
    # all mirror times achieving the best score
    alls = [u for u in mtimes if len(Sf[t] & Sm[u]) == sc]
    print('fwd %5d (live %2d) -> mirror %5d..%5d  overlap %2d/%2d   %s' % (t, len(Sf[t]), alls[0], alls[-1], sc, len(Sm[best]), OPS[t]))
