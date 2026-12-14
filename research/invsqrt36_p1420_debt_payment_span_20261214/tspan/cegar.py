# CEGAR: find multi-cut linear decomposition of debt k valid on the FULL domain.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
from heavy import heavy
C = S.load('parent.kmb'); ops = C.ops
k = int(sys.argv[1]); after = int(sys.argv[2])
extra = []
rng = np.random.default_rng(1)
full_cache = {}
def full_values(points):
    need = sorted(set(points) - set(full_cache))
    if need:
        with heavy('cegar replay'):
            r = S.replay(C, snap_ops=need)
        for t in need: full_cache[t] = r['snaps'][t]
        del r
    return full_cache
for it in range(12):
    base = make_sample(16384 - 64 * ((len(extra) + 63) // 64), 777 + it)
    xs = np.unique(np.concatenate([base, np.array(extra, np.uint64)]))
    pad = (-len(xs)) % 64
    if pad:
        more = rng.choice(np.arange(1, S.NX + 1), pad * 4, replace=False).astype(np.uint64)
        more = np.setdiff1d(more, xs)[:pad]; xs = np.sort(np.concatenate([xs, more]))
    NW = len(xs) // 64
    segs, debts, depth = clean_segments(C, xs)
    q, v = debts[k]
    B = Basis(NW); ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF)); B.add(ALL, 0); vecs = [None]
    for s in segs:
        lo = max(s['t1'], after) + 1; hi = s['t2']
        pts = [t for t in range(lo, hi + 1) if depth[t] == 0]
        if not pts: continue
        vecs.append((s['q'], pts[0])); B.add(s['v'], len(vecs) - 1)
    r, c = B.reduce(v, True)
    if r.any():
        print('iter', it, 'NOT in span on sample of', len(xs), '-> no decomposition'); break
    terms = [vecs[i] for i in range(1, len(vecs)) if (c >> i) & 1]; const = c & 1
    # full-domain check
    fv = full_values([k] + [t for (_, t) in terms])
    tot = fv[k][q].copy()
    for (qq, t) in terms: tot ^= fv[t][qq]
    if const: tot ^= S.ALL
    # mask padding lanes
    tot[-1] &= np.uint64((1 << (S.NX - 64 * (S.W - 1))) - 1)
    bad = S.unpack(tot).nonzero()[0]
    print('iter', it, 'sample', len(xs), 'terms', len(terms), 'full-domain mismatches', len(bad), flush=True)
    if len(bad) == 0:
        json.dump(dict(k=k, after=after, terms=terms, const=int(const)), open('tspan/decomp_%d.json' % k, 'w'))
        print('VERIFIED decomposition', terms, 'const', const); break
    extra.extend([int(b) + 1 for b in bad[:256]])
