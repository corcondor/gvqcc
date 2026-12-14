import sys, json
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
with heavy('errprof'):
    C = S.load('parent.kmb')
    r0 = S.replay(C); th = S.theta(r0); del r0
    err = S.error(th)
    tg, tl = S.targets()
    np.save('err_parent.npy', err)
x = np.arange(1, S.NX + 1)
ratio = err.astype(np.float64) / tl.astype(np.float64)
print('signed ratio: min %.6f max %.6f mean %.6f' % (ratio.min(), ratio.max(), ratio.mean()))
k = np.floor(np.log2(x) / 2).astype(int)   # x in [4^k, 4^(k+1))
for kk in range(k.max() + 1):
    m = k == kk
    r = ratio[m]
    print('k=%2d x in [%8d,%8d) n=%8d  max|r|=%.4f  min=%.4f max=%.4f  frac|r|>0.5=%.5f  >0.75=%.6f' % (
        kk, 4 ** kk, 4 ** (kk + 1), m.sum(), np.abs(r).max(), r.min(), r.max(), (np.abs(r) > 0.5).mean(), (np.abs(r) > 0.75).mean()))
top = np.argsort(-np.abs(ratio))[:25]
print('top |ratio| x:', [(int(i + 1), round(float(ratio[i]), 4)) for i in top])
# error in units of 2^-64 turns vs target magnitude: estimate the effective relative precision
rel = np.abs(err.astype(np.float64)) / tg.astype(np.float64).clip(1)
print('relative error quantiles (log2):', [round(float(np.log2(np.quantile(rel, q) + 1e-300)), 2) for q in (0.5, 0.9, 0.99, 0.999, 1.0)])
