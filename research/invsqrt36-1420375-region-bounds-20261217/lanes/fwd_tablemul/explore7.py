# identify the quotient words of the divisions: read digit words as integers and regress on candidates
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/w_push10/numer')
import numpy as np
from lib import *
import model as M
T = Trace('all')
F = M.forward(T.xs)
V = F['V'].astype(np.float64); n = F['n'].astype(np.float64); rho = F['rho'].astype(np.float64)
valid = T.xs >= 4096
def word(W, wires):
    v = np.zeros(W.shape[1], np.int64)
    for q in wires:          # MSB first
        v = (v << 1) | W[q].astype(np.int64)
    return v
def fit(y, x, nm):
    yv = y[valid].astype(np.float64); xv = x[valid]
    A = np.vstack([xv, np.ones_like(xv)]).T
    c, res, *_ = np.linalg.lstsq(A, yv, rcond=None)
    r = yv - A @ c
    print('   %-28s slope %.6g (log2 %.3f) icpt %.4g  resid std %.4g max %.4g  corr %.6f' % (nm, c[0], np.log2(abs(c[0]) + 1e-300), c[1], r.std(), np.abs(r).max(), np.corrcoef(xv, yv)[0, 1]))
k = int(sys.argv[1]); wires = [int(a) for a in sys.argv[2].split(',')]
W = T.wires(k)
y = word(W, wires)
print('word at %d wires %s: range %d..%d' % (k, wires, y[valid].min(), y[valid].max()))
for nm, x in (('rho/V', rho / V), ('rho/V^2', rho / V ** 2), ('rho', rho), ('1/V', 1 / V), ('rho^2/V^4', (rho / V ** 2) ** 2),
              ('2^35/sqrt(n)', 2 ** 35 / np.sqrt(n)), ('V', V), ('n', n), ('rho/V^3', rho / V ** 3)):
    fit(y, x, nm)
