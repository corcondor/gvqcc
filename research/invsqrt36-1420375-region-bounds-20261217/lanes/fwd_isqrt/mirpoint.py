# mirpoint.py -- find mirror op indices where the parent's full state (zero branch) equals the forward state at op K
import sys, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S
from heavy import heavy
import importlib.util
KS = [2783, 1789, 823]
LO, HI = 14000, 20644
with heavy('fwd_isqrt mirpoint'):
    C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb')
    r = S.replay(C, outcomes=None, snap_ops=KS)
    ref = {k: r['snaps'][k] for k in KS}
    sig = {k: ref[k][:, :8].copy() for k in KS}
    hits = {k: [] for k in KS}
    def hook(k, qs, Q):
        if LO <= k < HI:
            for kk in KS:
                if np.array_equal(Q[:, :8], sig[kk]) and np.array_equal(Q, ref[kk]):
                    hits[kk].append(k + 1)     # state AFTER op k == state BEFORE op k+1
    S.replay(C, outcomes=None, hook=hook)
for k in KS:
    h = hits[k]
    print('forward state before op', k, ': equal mirror states before ops', h[:5], '...', h[-5:], 'count', len(h))
json.dump({str(k): v for k, v in hits.items()}, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/mirpoint.json', 'w'))
