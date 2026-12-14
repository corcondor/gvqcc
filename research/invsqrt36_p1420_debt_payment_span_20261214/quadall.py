# For every live wire at time t: is it in span{1, w_i, w_i w_j} of the OTHER live wires? (random 131072-sample, exact over
# GF(2)); a positive is re-checked on the full domain.
import sys, itertools
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import numpy as np
import invsim as S
from heavy import heavy
C = S.load('parent.kmb')
T = [int(a) for a in sys.argv[1].split(',')]
nsamp = int(sys.argv[2]) if len(sys.argv) > 2 else 131072
with heavy('quadall'):
    r = S.replay(C, snap_ops=T)
rng = np.random.default_rng(11)
def pk(b):
    pad = (-len(b)) % 64
    if pad: b = np.concatenate([b, np.zeros(pad, np.uint8)])
    return np.packbits(b, bitorder='little').view(np.uint64)
def span_test(bits, oth, wq):
    names, vecs = ['1'], [pk(np.ones(len(bits[wq]), np.uint8))]
    for q in oth: names.append('q%d' % q); vecs.append(pk(bits[q]))
    for a, b in itertools.combinations(oth, 2): names.append('q%d*q%d' % (a, b)); vecs.append(pk(bits[a] & bits[b]))
    piv = []
    for i, v in enumerate(vecs):
        v = v.copy(); combo = 1 << i
        for (w, m, bv, bc) in piv:
            if int(v[w]) & m: v ^= bv; combo ^= bc
        nz = np.nonzero(v)[0]
        if len(nz) == 0: continue
        w = int(nz[0]); vv = int(v[w]); piv.append((w, vv & -vv, v, combo))
    tv = pk(bits[wq]).copy(); tc = 0
    for (w, m, bv, bc) in piv:
        if int(tv[w]) & m: tv ^= bv; tc ^= bc
    return (not tv.any()), [names[i] for i in range(len(vecs)) if (tc >> i) & 1]
for t in T:
    Qs = r['snaps'][t]
    live = [q for q in range(36) if Qs[q].any()]
    idx = np.sort(rng.choice(S.NX, nsamp, replace=False))
    full = {q: S.unpack(Qs[q]).astype(np.uint8) for q in live}
    bits = {q: full[q][idx] for q in live}
    hits = []
    for wq in live:
        ok, expr = span_test(bits, [q for q in live if q != wq], wq)
        if ok:
            ok2, expr2 = span_test(full, [q for q in live if q != wq], wq)
            hits.append((wq, ok2, len(expr2), ' + '.join(expr2[:12])))
    print('t', t, 'live', len(live), 'quadratic-redundant wires:', [(h[0], h[1], h[2]) for h in hits])
    for h in hits: print('   q%d full=%s terms=%d : %s' % h)
