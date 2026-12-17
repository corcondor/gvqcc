# identify division quotients numerically
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/w_push10/numer')
import numpy as np
from lib import *
import model as M
T = Trace('all')
F = M.forward(T.xs)
V = F['V'].astype(np.int64); n = F['n'].astype(np.int64); rho = F['rho'].astype(np.int64)
valid = T.xs >= 4096
D = V >> 6; v = V & 63
def word(W, wires, inv=()):
    val = np.zeros(W.shape[1], np.int64)
    for q in wires:
        b = W[q].astype(np.int64)
        if q in inv: b = 1 - b
        val = (val << 1) | b
    return val
def fit(y, x, nm):
    yv = y[valid].astype(np.float64); xv = x[valid].astype(np.float64)
    A = np.vstack([xv, np.ones_like(xv)]).T
    c, *_ = np.linalg.lstsq(A, yv, rcond=None)
    r = yv - A @ c
    print('   %-30s slope %.8g (log2 %.4f) icpt %.6g  resid std %.4g max %.4g' % (nm, c[0], np.log2(abs(c[0]) + 1e-300), c[1], r.std(), np.abs(r).max()))
    return c, r
W1 = T.wires(2783)
d1 = [5, 6, 11, 2, 19, 4, 3, 0, 32, 22, 31, 25, 29]
y1 = word(W1, d1)
print('division #1 digits word (q5 first) at 2783')
fit(y1, rho.astype(np.float64) / V, 'rho/V')
fit(y1, rho.astype(np.float64) / (V >> 3), 'rho/(V>>3)')
W2 = T.wires(3881)
d2 = [26, 8, 20, 12, 33, 10, 5, 6, 11, 2, 19, 4, 3, 0, 32, 22, 31, 25, 29]
y2 = word(W2, d2)
print('division #2 digits word (q26 first) at 3881')
for nm, x in (('(v+rho/V)/D', (v + rho / V) / D), ('v/D', v / D), ('n/(D V)', n / (D * V)), ('rho/V^2', rho / V ** 2),
              ('64n/V^2', 64 * n / V ** 2), ('(64n-4096D^2)/D^2', (64 * n - 4096 * D * D) / D ** 2)):
    fit(y2, x.astype(np.float64), nm)
def mfit(y, Xs, names, title):
    yv = y[valid].astype(np.float64)
    A = np.vstack([x[valid].astype(np.float64) for x in Xs] + [np.ones(valid.sum())]).T
    c, *_ = np.linalg.lstsq(A, yv, rcond=None)
    r = yv - A @ c
    print(title, ' '.join('%s=%.6g' % (nm, ci) for nm, ci in zip(names + ['1'], c)), ' resid std %.4g max %.4g' % (r.std(), np.abs(r).max()))
    return c, r
y1b = word(W1, d1[1:])
mfit(y1b, [rho / V], ['rho/V'], 'div1 (q6..q29):')
for drop in range(0, 3):
    y2b = word(W2, d2[drop:])
    mfit(y2b, [v / D, rho / (V * D), 1.0 / D], ['v/D', 'rho/(VD)', '1/D'], 'div2 drop %d:' % drop)
