# Full-domain check (CEGAR) of a combined payment for top-level HMR debt k:
#   v_k == const + sum Z-terms (clean segment values after k) + sum CZ-terms (products of clean wires at time t)
# Sample-based decomposition, then verified on all 3,133,452 inputs; counterexamples are added and it retries.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
from heavy import heavy
import quadspan_lib as QL

C = S.load('parent.kmb'); ops = C.ops; NQ = C.nq
k = int(sys.argv[1]); t = int(sys.argv[2])
TRI = [tuple(x) for x in json.loads(sys.argv[3])] if len(sys.argv) > 3 else []   # CCZ triples at time t (paid)
extra = []; rng = np.random.default_rng(3)
full = {}
def full_snaps(tw):
    """tw: dict time -> set(wires).  Stores only the needed (time, wire) planes; replays in chunks to bound memory."""
    need = {tt: ws for tt, ws in tw.items() if any((tt, w) not in full for w in ws)}
    ts = sorted(need)
    for i in range(0, len(ts), 12):
        chunk = ts[i:i + 12]
        with heavy('quadcegar replay'):
            r = S.replay(C, snap_ops=chunk)
        for tt in chunk:
            for w in need[tt]: full[(tt, w)] = r['snaps'][tt][w].copy()
        del r
    return full
result = None
for it in range(10):
    base = QL.sample(4096 - 64 * ((len(extra) + 63) // 64), 4242 + it)
    xs = np.unique(np.concatenate([base, np.array(extra, np.uint64)]))
    pad = (-len(xs)) % 64
    if pad:
        more = np.setdiff1d(rng.choice(np.arange(1, S.NX + 1), pad * 4, replace=False).astype(np.uint64), xs)[:pad]
        xs = np.sort(np.concatenate([xs, more]))
    NW = len(xs) // 64; ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
    segs, debts, depth = clean_segments(C, xs)
    if k not in debts: print('debt not clean on this sample'); break
    q, v = debts[k]
    v = v.copy()
    snaps = [QL.snap_run(C, xs, s, [t]) for s in (0, 11, 22)]
    Qs = snaps[0][t]
    clean = [w for w in range(NQ) if Qs[w].any() and all(np.array_equal(Qs[w], sn[t][w]) for sn in snaps[1:])]
    B = Basis(NW); vecs = [('const',)]; B.add(ALL, 0)
    for s in segs:
        lo = max(s['t1'], k) + 1; hi = s['t2']
        pts = [tt for tt in range(lo, min(hi, lo + 4000) + 1) if depth[tt] == 0]
        if not pts: continue
        vecs.append(('Z', s['q'], pts[0])); B.add(s['v'], len(vecs) - 1)
    for i in range(len(clean)):
        for j in range(i + 1, len(clean)):
            vecs.append(('CZ', clean[i], clean[j], t)); B.add(Qs[clean[i]] & Qs[clean[j]], len(vecs) - 1)
    for (a_, b_, c_) in TRI: v ^= Qs[a_] & Qs[b_] & Qs[c_]
    r, c = B.reduce(v, True)
    if r.any():
        print('iter', it, 'NOT in span on sample of', len(xs)); break
    terms = [vecs[i] for i in range(len(vecs)) if (c >> i) & 1]
    zt = [x for x in terms if x[0] == 'Z']; czt = [x for x in terms if x[0] == 'CZ']; const = any(x[0] == 'const' for x in terms)
    tw = {k: {q}, t: set()}
    for x in zt: tw.setdefault(x[2], set()).add(x[1])
    for x in czt: tw[t].update((x[1], x[2]))
    for (a_, b_, c_) in TRI: tw[t].update((a_, b_, c_))
    fs = full_snaps(tw)
    tot = fs[(k, q)].copy()
    for x in zt: tot ^= fs[(x[2], x[1])]
    for x in czt: tot ^= fs[(t, x[1])] & fs[(t, x[2])]
    for (a_, b_, c_) in TRI: tot ^= fs[(t, a_)] & fs[(t, b_)] & fs[(t, c_)]
    if const: tot ^= S.ALL
    tot[-1] &= np.uint64((1 << (S.NX - 64 * (S.W - 1))) - 1)
    bad = S.unpack(tot).nonzero()[0]
    print('iter', it, 'sample', len(xs), 'Z terms', len(zt), 'CZ terms', len(czt), 'const', const, 'full-domain mismatches', len(bad), flush=True)
    if len(bad) == 0:
        result = dict(k=k, t=t, Z=[(x[1], x[2]) for x in zt], CZ=[(x[1], x[2]) for x in czt], CCZ=[list(x) for x in TRI], const=bool(const))
        json.dump(result, open('tspan/qdecomp_%d_%d.json' % (k, t), 'w'))
        print('VERIFIED full-domain decomposition'); break
    extra.extend([int(b) + 1 for b in bad[:256]])
