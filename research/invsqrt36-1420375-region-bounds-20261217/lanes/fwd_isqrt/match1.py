# match1.py -- sample-based identification of wire values in the forward region against candidate arithmetic quantities.
import sys, json, collections
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import numpy as np, fsim

END = int(sys.argv[1]) if len(sys.argv) > 1 else 3600
C = fsim.load()
rng = np.random.default_rng(5)
xs = np.unique(np.concatenate([np.arange(1, 2000), rng.integers(1, fsim.NX + 1, 40000),
                               np.array([fsim.NX, 2**21, 2**21 - 1, 2**20, 2**20 - 1, 2**22 - 1 if 2**22 - 1 <= fsim.NX else fsim.NX])]))
n = len(xs)
qd = fsim.quantities(xs)
N = qd['N']; k = qd['k']
cand = {}


def addbits(name, v, nb):
    v = np.asarray(v, dtype=np.int64)
    for b in range(nb):
        pl = ((v >> b) & 1).astype(np.uint8)
        if pl.min() == pl.max():
            continue
        cand.setdefault(pl.tobytes(), '%s[%d]' % (name, b))
        cand.setdefault((pl ^ 1).tobytes(), '~%s[%d]' % (name, b))


addbits('x', xs, 22)
addbits('N', N, 22)
addbits('k', k, 4)
addbits('s', qd['s'], 4)
for i in range(1, 11):
    addbits('[k>=%d]' % i, (k >= i).astype(np.int64), 1)
# restoring / non-restoring isqrt traces on N with 13 pairs (2 zero pairs appended)
NN = N << 4                       # 26 bits, 13 pairs
Q = np.zeros(n, dtype=np.int64); R = np.zeros(n, dtype=np.int64)
Qn = np.zeros(n, dtype=np.int64); Rn = np.zeros(n, dtype=np.int64)
for j in range(1, 14):
    pair = (NN >> (26 - 2 * j)) & 3
    # restoring
    T = 4 * R + pair - (4 * Q + 1)
    ok = T >= 0
    addbits('T%d' % j, T & 0xFFFF, 16)
    R = np.where(ok, T, 4 * R + pair)
    Q = 2 * Q + ok
    addbits('q%d' % j, Q, 14)
    addbits('R%d' % j, R, 15)
    # non-restoring
    Rn = np.where(Rn >= 0, 4 * Rn + pair - (4 * Qn + 1), 4 * Rn + pair + (4 * Qn + 3))
    Qn = 2 * Qn + (Rn >= 0)
    addbits('Rn%d' % j, Rn & 0xFFFF, 16)
print('candidates', len(cand))
st = fsim.init_sample(C, xs)
hits = collections.OrderedDict()
# initial
for q in range(C.nq):
    nm = cand.get(st[q].tobytes())
    if nm:
        hits.setdefault(-1, []).append((q, nm))
from invsim import _MODS


def on_op(kk, s):
    ln, name, qa, bb, cond, nn = C.ops[kk]
    if name in _MODS:
        for i in _MODS[name]:
            q = qa[i]
            nm = cand.get(s[q].tobytes())
            if nm:
                hits.setdefault(kk, []).append((q, nm))


fsim.run_sample(C, st, 0, END, on_op=on_op)
for kk, v in hits.items():
    print(kk, ' '.join('q%d=%s' % (q, nm) for q, nm in v))
