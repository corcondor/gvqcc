import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/retain')
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
import os
os.chdir('C:/Users/81808/.openclaw/gvqcc/isq36/p1420')
from retain_lib import *
with heavy('retain2'):
    occ = full_liveness(None)
ex, vals, tof = sample_replay(None)
recs = []; lastrec = {}
for (k, q, v) in vals:
    if q in lastrec:
        j = lastrec[q]; c, _, qq, vv = recs[j]; recs[j] = (c, k, qq, vv)
    recs.append((k, 10 ** 9, q, v)); lastrec[q] = len(recs) - 1
cs = np.array([r[0] for r in recs]); ds = np.array([r[1] for r in recs]); VEC = np.stack([r[3] for r in recs])
full = np.flatnonzero(occ >= 36)
wl = []
hits = []
for k in sorted(tof):
    fs, Sm = tof[k]
    p = np.searchsorted(full, k) - 1
    w = int(full[p]) if p >= 0 else -1
    wl.append(k - w)
    basis = echelon([ONES] + [Sm[q] for q in range(NQ)])
    R = reduce_rows(np.stack(fs), basis)
    sel = np.flatnonzero((cs < k) & (ds <= k))
    Hr = reduce_rows(VEC[sel], basis)
    hv = {}
    for j, row in zip(sel, Hr):
        if row.any(): hv.setdefault(row.tobytes(), []).append(int(j))
    for i in range(len(fs)):
        m = hv.get(R[i].tobytes())
        if m:
            j = m[-1]
            # how many full-width ops lie between the source's disappearance and k
            nfull = int(((full >= recs[j][1]) & (full <= k)).sum())
            hits.append(dict(k=k, op=ops[k][1], which=i, src_wire=recs[j][2], src_created=int(recs[j][0]), src_gone=int(recs[j][1]), full_between=nfull, occ_k=int(occ[k])))
wl = np.array(wl)
print('window length (ops since last full-width moment) for toffolis: median %d, p90 %d, max %d' % (np.median(wl), np.percentile(wl, 90), wl.max()))
print('no-width-limit retention hits:', len(hits))
for h in hits: print('  ', h)
# where are the full-width stretches?
iv = []; s = full[0]; p = full[0]
for k in full[1:]:
    if k != p + 1: iv.append((int(s), int(p))); s = k
    p = k
iv.append((int(s), int(p)))
print('full-width intervals:', len(iv))
big = sorted(iv, key=lambda t: t[0] - t[1])[:25]
print('longest:', [(a, b, b - a + 1) for a, b in sorted(big)])
json.dump(dict(hits=hits, full_intervals=iv), open('retain/nowidth_hits.json', 'w'))
