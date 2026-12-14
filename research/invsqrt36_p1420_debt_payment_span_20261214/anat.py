import sys, json, time, collections
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction
t0 = time.time()
with heavy('p1420 check'):
    C = S.load('parent.kmb')
    open('parent.kmx', 'w', encoding='utf-8').write('\n'.join(C.lines))
    print('ops', len(C.ops), 'nq', C.nq, 'nb', C.nb, 'hmr', len(C.hmr))
    print(dict(collections.Counter(o[1] for o in C.ops)))
    res = S.check(C, K=4, seed=11, verbose=False)
    print(json.dumps(res['zero_branch']), 'ndiff', res['n_diff_vectors'], 'ok', res['ok'])
    r0 = S.replay(C); th0 = S.theta(r0); err = S.error(th0); del r0
    est = S.estimate(C, chunks=12, seed=5, err=err)
    pt = est.pop('_per_tof')
    print(json.dumps({k: v for k, v in est.items() if k != 'per_op_exec_prob'}))
    json.dump({str(k): v for k, v in pt.items()}, open('per_tof.json', 'w'))
with open('ops.txt', 'w') as f:
    for k, o in enumerate(C.ops):
        f.write('%d\t%s\n' % (k, C.lines[o[0] - 1]))
print('seconds', round(time.time() - t0, 1))
