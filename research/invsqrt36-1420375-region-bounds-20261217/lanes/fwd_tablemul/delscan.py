# Complete single-CCX deletion map of the exclusive forward region [3513,4418): exact phase change on all
# 3,133,452 inputs (no angle refit; screen3 showed refit cannot rescue these).  One heavy() section.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from heavy import heavy
import evaltool as E

LO, HI = int(sys.argv[1]), int(sys.argv[2])
out = []
t0 = time.time()
with heavy('fwd_tablemul delscan'):
    ev = E.Evaluator()
    tol = ev.tol
    m0 = tol - np.abs(ev.e0.astype(np.float64))
    ks = [k for k in range(LO, HI) if ev.C.ops[k][1] == 'CCX' and ev.C.ops[k][4] < 0]
    print('CCX in [%d,%d): %d' % (LO, HI, len(ks)), flush=True)
    for k in ks:
        ops = [o for i, o in enumerate(ev.C.ops[:E.CUT]) if i != k]
        err, F, d = ev.err_of(ops)
        df = np.abs(d.astype(np.float64))
        nz = int((d != 0).sum())
        beyond = int(((df > m0) & (d != 0)).sum())
        rec = dict(op=k, n_changed=nz, n_beyond_own_margin=beyond, max_ratio=float((df / tol).max()),
                   n_catastrophic=int((df > 1e12).sum()))
        out.append(rec)
        print(json.dumps(rec), '(%.0fs)' % (time.time() - t0), flush=True)
json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul/delscan_%d_%d.json' % (LO, HI), 'w'), indent=0)
print('min n_beyond_own_margin: %d' % min(r['n_beyond_own_margin'] for r in out))
