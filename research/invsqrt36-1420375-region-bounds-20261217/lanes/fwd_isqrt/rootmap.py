# rootmap.py -- at op K, best single root-bit match (incl. complement) for each wire, over a sample (x>=XMIN)
import sys, os, math
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
K = int(sys.argv[1]); XMIN = int(os.environ.get('XMIN', '4'))
C = fsim.load()
rng = np.random.default_rng(5)
xs = np.unique(np.concatenate([np.arange(XMIN, 1200), rng.integers(XMIN, fsim.NX + 1, 30000)]))
n = len(xs); qd = fsim.quantities(xs); N = qd['N']
NP = 30
roots = np.array([math.isqrt(int(v) << (2 * (NP - 11))) for v in N], dtype=object)
cand = {'r%d' % j: np.array([(int(r) >> (NP - j)) & 1 for r in roots], dtype=np.uint8) for j in range(2, NP + 1)}
for b in range(4): cand['k%d' % b] = ((qd['k'] >> b) & 1).astype(np.uint8)
st = fsim.init_sample(C, xs); fsim.run_sample(C, st, 0, K)
for q in range(C.nq):
    v = st[q]
    if v.min() == v.max():
        print('q%d const %d' % (q, v[0])); continue
    best = max(((nm, (v == pl).mean()) for nm, pl in cand.items()), key=lambda t: abs(t[1] - 0.5))
    print('q%d best %s%s agree %.5f  mean %.3f' % (q, '' if best[1] > 0.5 else '~', best[0], max(best[1], 1 - best[1]), v.mean()))
