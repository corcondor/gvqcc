import sys, json
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
path = sys.argv[1]; bits = [int(b) for b in sys.argv[2:]]
with heavy('focus'):
    C = S.load(path)
    # map bit number -> index in C.hmr
    idx = []
    for i, h in enumerate(C.hmr):
        k = h if isinstance(h, int) else h[0]
        ln, name, a, bb, cond, n = C.ops[k]
        if bb and bb[0] in bits: idx.append(i)
    print('focus idx', idx)
    res = S.check(C, K=6, seed=3, verbose=False, focus=idx)
    print('ok', res['ok'], 'ndiff', res['n_diff_vectors'], json.dumps(res['first_diff']))
