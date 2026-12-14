import sys, json, time
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
path = sys.argv[1]; K = int(sys.argv[2]) if len(sys.argv) > 2 else 8
t0 = time.time()
with heavy('verify ' + path):
    C = S.load(path)
    res = S.check(C, K=K, seed=7, verbose=False)
    print('check ok', res['ok'], 'ndiff', res['n_diff_vectors'], json.dumps(res['zero_branch'])[:400], flush=True)
    r0 = S.replay(C); err = S.error(S.theta(r0)); del r0
    est = S.estimate(C, chunks=12, seed=5, err=err)
    est.pop('_per_tof', None)
    print(json.dumps({k: v for k, v in est.items() if k != 'per_op_exec_prob'}))
print('%.0fs' % (time.time() - t0))
