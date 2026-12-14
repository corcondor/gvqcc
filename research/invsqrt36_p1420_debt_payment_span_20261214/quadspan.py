# Exact test: is wire w in span{1, w_i, w_i w_j} of the OTHER live wires at time t (all inputs)?  If yes, print the
# minimal-looking expression (reduced basis coefficients) so the recomputation cost can be read off.
import sys, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
t = int(sys.argv[1]); wq = int(sys.argv[2]); nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 0
with heavy('quadspan'):
    r = S.replay(C, snap_ops=[t])
Qs = r['snaps'][t]
live = [q for q in range(36) if S.unpack(Qs[q]).any()]
oth = [q for q in live if q != wq]
if nsamp:
    rng = np.random.default_rng(7)
    idx = np.sort(rng.choice(S.NX, nsamp, replace=False))
else:
    idx = np.arange(S.NX)
bits = {q: S.unpack(Qs[q])[idx].astype(np.uint8) for q in live}
def pk(b): return np.packbits(b, bitorder='little').view(np.uint64) if len(b) % 64 == 0 else np.packbits(np.concatenate([b, np.zeros(64 - len(b) % 64, np.uint8)]), bitorder='little').view(np.uint64)
names, vecs = ['1'], [pk(np.ones(len(idx), np.uint8))]
for q in oth:
    names.append('q%d' % q); vecs.append(pk(bits[q]))
for a, b in itertools.combinations(oth, 2):
    names.append('q%d*q%d' % (a, b)); vecs.append(pk(bits[a] & bits[b]))
target = pk(bits[wq])
# RREF with tracking of combinations (as python int bitmasks over the generator list)
piv = []    # (word, bitmask, vec, combo)
for i, v in enumerate(vecs):
    v = v.copy(); combo = 1 << i
    for (w, m, bv, bc) in piv:
        if int(v[w]) & m:
            v ^= bv; combo ^= bc
    nz = np.nonzero(v)[0]
    if len(nz) == 0: continue
    w = int(nz[0]); vv = int(v[w]); m = vv & -vv
    piv.append((w, m, v, combo))
tv = target.copy(); tc = 0
for (w, m, bv, bc) in piv:
    if int(tv[w]) & m:
        tv ^= bv; tc ^= bc
print('t', t, 'q%d' % wq, 'generators', len(vecs), 'rank', len(piv), 'in quadratic span:', not tv.any())
if not tv.any():
    terms = [names[i] for i in range(len(vecs)) if (tc >> i) & 1]
    print('expression (one representative, %d terms):' % len(terms), ' + '.join(terms))
