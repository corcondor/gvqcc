# Can the two unconditional T gates (ops 184, 7131) be absorbed into one of the 33 general rotations (same Boolean
# function of x)?  Also check against every wire value present right before each rotation (CX-conjugated parities
# are not considered here).
import sys, json, hashlib
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb'); ops = C.ops
rot = [k for k, o in enumerate(ops) if o[1] == 'Z_POW' and o[4] < 0 and k not in (184, 7102, 7131, 7237, 20529)]
rot = [k for k in rot if 7400 < k < 8500]
print('general rotations:', len(rot))
with heavy('tabsorb'):
    r = S.replay(C, snap_ops=[184, 7131] + rot)
    sn = r['snaps']
    def val(k): return sn[k][ops[k][2][0]]
    T = {k: val(k) for k in (184, 7131)}
    R = {k: val(k) for k in rot}
    for t, v in T.items():
        pop = int(np.unpackbits(v.view(np.uint8)).sum())
        hits = [k for k in rot if np.array_equal(R[k], v) or np.array_equal(R[k] ^ S.ALL, v)]
        print('T at', t, 'support', pop, 'equal to rotation feature at', hits)
    # also: is T value equal to ANY wire value at the time of any rotation (could re-route the rotation)?
    for t, v in T.items():
        hv, hc = v.tobytes(), (v ^ S.ALL).tobytes()
        found = []
        for k in rot:
            Q = sn[k]
            for q in range(C.nq):
                b = Q[q].tobytes()
                if b == hv or b == hc:
                    found.append((k, q))
        print('T at', t, 'present as a wire at rotation times:', found[:10])
