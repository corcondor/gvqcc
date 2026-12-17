# width1.py -- live-width profile (wires not identically 0 over a sample incl. x=1..3) over forward ops [0, 3514)
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim
C = fsim.load()
rng = np.random.default_rng(9)
xs = np.unique(np.concatenate([np.arange(1, 3000), rng.integers(1, fsim.NX + 1, 20000)]))
st = fsim.init_sample(C, xs)
prof = np.zeros(3515, dtype=np.int64)
def on_op(k, s):
    prof[k] = int((s.max(axis=1) > 0).sum())
fsim.run_sample(C, st, 0, 3514, on_op=on_op)
# fill non-modifying ops with previous value
for k in range(1, 3514):
    if prof[k] == 0: prof[k] = prof[k - 1]
blocks = [(0, 208, 'A ladder'), (208, 640, 'B odd-bit/exp'), (640, 726, 'C CSWAP shift'), (726, 823, 'D linear/cleanup'),
          (823, 1789, 'E exact isqrt st2-13'), (1789, 2783, 'F tail r14-r26'), (2783, 3514, 'G division')]
for a, b, nm in blocks:
    seg = prof[a:b]
    print('%-22s [%5d,%5d) live min %2d max %2d  full36 ops %d' % (nm, a, b, seg.min(), seg.max(), int((seg >= 36).sum())))
# per isqrt stage max width
cc = [k for k, o in enumerate(C.ops[:3514]) if o[1] in ('CCX', 'CSWAP')]
np.save('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/width_profile.npy', prof)
print('max over [823,3514):', prof[823:3514].max(), ' ops at 36:', int((prof[823:3514] >= 36).sum()), ' at >=35:', int((prof[823:3514] >= 35).sum()))
