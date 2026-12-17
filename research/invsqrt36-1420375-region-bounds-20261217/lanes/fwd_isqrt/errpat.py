# errpat.py -- structure of the parent's approximate root error (got - floor(sqrt(N<<30))) vs the exact remainder
import numpy as np, json
xs = np.arange(1, 3133453, dtype=np.int64)
e = np.floor(np.log2(xs.astype(np.float64))).astype(np.int64)
e = np.where((1 << (e + 1)) <= xs, e + 1, e); e = np.where((1 << e) > xs, e - 1, e)
k = 10 - e // 2
N = xs << (2 * k); M = N << 30
r = np.floor(np.sqrt(M.astype(np.float64))).astype(np.int64)
r = np.where(r * r > M, r - 1, r); r = np.where((r + 1) * (r + 1) <= M, r + 1, r)
got = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/got_root_2783.npy')
d = got - r; big = xs >= 4
rem = M - r * r
fr = rem / (2.0 * r + 1)          # ~ fractional part of sqrt
bins = np.linspace(0, 1, 21)
h = np.digitize(fr, bins) - 1
print('frac-bin  n   P(err=+1)  P(err=-1)')
for b in range(20):
    s = big & (h == b)
    print('%.2f-%.2f %7d  %.4f  %.4f' % (bins[b], bins[b + 1], s.sum(), (d[s] == 1).mean(), (d[s] == -1).mean()))
# dependence on k (exponent class)
for kk in range(0, 10):
    s = big & (k == kk)
    print('k=%d n=%d P+1=%.4f P-1=%.4f' % (kk, s.sum(), (d[s] == 1).mean(), (d[s] == -1).mean()))
# best constant offset c such that floor(sqrt(M) + c) matches got most often
for c in [0.0, 0.1, 0.15, 0.17, 0.2, 0.25]:
    est = r + (fr >= 1 - c)
    print('c=%.2f match %.4f' % (c, (est[big] == got[big]).mean()))
