import sys, itertools
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
C = fsim.load()
import os; XMIN = int(os.environ.get("XMIN", "4"))
rng = np.random.default_rng(5)
xs = np.unique(np.concatenate([np.arange(XMIN, 1200), rng.integers(XMIN, fsim.NX + 1, 30000)]))
qd = fsim.quantities(xs); N = qd['N']; k = qd['k']
op = int(sys.argv[1]); wires = [int(w) for w in sys.argv[2].split(',')]
st = fsim.init_sample(C, xs); sn = fsim.run_sample(C, st, 0, op + 1, snaps=[op])[op]
var = {('N%d' % b): ((N >> b) & 1) for b in range(22)}
for b in range(4): var['k%d' % b] = (k >> b) & 1
var['k0z'] = (k == 0).astype(np.int64); var['x21'] = (xs >> 21) & 1
for w in wires:
    v = sn[w].astype(np.int64)
    found = False
    for r in range(1, 4):
        for comb in itertools.combinations(sorted(var), r):
            key = np.zeros(len(xs), dtype=np.int64)
            for c in comb: key = key * 2 + var[c]
            ok = True; tt = {}
            for kv in np.unique(key):
                vals = np.unique(v[key == kv])
                if len(vals) > 1: ok = False; break
                tt[int(kv)] = int(vals[0])
            if ok:
                print('op %d q%d determined by %s: %s' % (op, w, comb, tt)); found = True; break
        if found: break
    if not found: print('op %d q%d not determined by <=3 vars' % (op, w))
