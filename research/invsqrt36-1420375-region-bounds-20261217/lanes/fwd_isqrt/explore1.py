import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
C = fsim.load()
xs = np.array([1, 2, 3, 4, 5, 7, 8, 100, 1000, 65535, 1048576, 2097151, 3133452, 2097152, 1234567, 777777])
qd = fsim.quantities(xs)
st = fsim.init_sample(C, xs)
B = [0, 208, 350, 586, 640, 726, 793, 820, 836]
sn = fsim.run_sample(C, st, 0, 840, snaps=B)
for i, x in enumerate(xs):
    print('x=%d e=%d s=%d k=%d N=%d (%s)' % (x, qd['e'][i], qd['s'][i], qd['k'][i], qd['N'][i], bin(qd['N'][i])))
    for b in B:
        s_ = sn[b][:, i]
        print('  %4d  q0..21 %s | q22..35 %s' % (b, ''.join(str(v) for v in s_[:22][::-1]), ''.join(str(v) for v in s_[22:36])))
