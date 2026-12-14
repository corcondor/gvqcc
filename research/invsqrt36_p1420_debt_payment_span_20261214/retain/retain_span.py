# Retention through full-width moments: a kept value h needs a physical copy only while it is NOT an affine function of
# the live wires.  For each no-width hit (k, h), test h in span(live(t),1) at every full-width slice t in [src_gone, k].
import sys, json, time, os
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/retain')
sys.path.insert(0, 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
os.chdir('C:/Users/81808/.openclaw/gvqcc/isq36/p1420')
from retain_lib import *
d = json.load(open('retain/nowidth_hits.json'))
hits = d['hits']
with heavy('retain3'):
    occ = full_liveness(None)
# slice occupancy before each op: recompute from live counts (occ is max(before,after)); use occ>=36 as 'full'
ex, vals, tof = sample_replay(None)
# value vectors of each hit's source: the value present on src_wire just before src_gone
need = {}
recs = []; lastrec = {}
for (k, q, v) in vals:
    if q in lastrec:
        j = lastrec[q]; c, _, qq, vv = recs[j]; recs[j] = (c, k, qq, vv)
    recs.append((k, 10 ** 9, q, v)); lastrec[q] = len(recs) - 1
key = {(r[0], r[2]): r[3] for r in recs}
H = []
for h in hits:
    H.append(key[(h['src_created'], h['src_wire'])])
H = np.stack(H)
lo = np.array([h['src_gone'] for h in hits]); hi = np.array([h['k'] for h in hits])
ok = np.ones(len(hits), bool); nfull = np.zeros(len(hits), int); nbad = np.zeros(len(hits), int); firstbad = np.full(len(hits), -1)
# replay again on samples, testing at full slices
Sm = init_state(); B = np.zeros(C.nb + 8, bool); cur = True; stack = []
for t, (ln, name, a, bb, cond, n) in enumerate(ops):
    if occ[t] >= 36:
        act = np.flatnonzero((lo <= t) & (hi >= t) & ok)
        if len(act):
            basis = echelon([ONES] + [Sm[q] for q in range(NQ)])
            R = reduce_rows(H[act], basis)
            inspan = ~R.any(axis=1)
            nfull[act] += 1
            bad = act[~inspan]
            nbad[bad] += 1
            for b in bad:
                if firstbad[b] < 0: firstbad[b] = t
            ok[bad] = False
    if name == 'PUSH_CONDITION':
        stack.append(cur); cur = cur and bool(B[cond]); continue
    if name == 'POP_CONDITION':
        cur = stack.pop(); continue
    if not (cur and (cond < 0 or B[cond])):
        continue
    if name == 'X': Sm[a[0]] ^= S.ALL
    elif name == 'CX': Sm[a[1]] ^= Sm[a[0]]
    elif name == 'CCX': Sm[a[2]] ^= Sm[a[0]] & Sm[a[1]]
    elif name == 'CSWAP':
        dd = (Sm[a[1]] ^ Sm[a[2]]) & Sm[a[0]]; Sm[a[1]] ^= dd; Sm[a[2]] ^= dd
    elif name == 'SWAP':
        tt = Sm[a[0]].copy(); Sm[a[0]] = Sm[a[1]]; Sm[a[1]] = tt
    elif name in ('HMR', 'R'):
        Sm[a[0]] = 0
        if name == 'HMR': B[bb[0]] = False
    elif name == 'BIT_INVERT': B[bb[0]] = not B[bb[0]]
    elif name == 'BIT_STORE0': B[bb[0]] = False
    elif name == 'BIT_STORE1': B[bb[0]] = True
print('hits passing (in span at every full-width slice):', int(ok.sum()), 'of', len(hits))
for i in np.flatnonzero(ok):
    print('  ', hits[i], 'full slices checked', nfull[i])
order = np.argsort([h['full_between'] for h in hits])
print('closest failures:')
for i in order[:12]:
    if not ok[i]:
        print('  k=%d src=%d@%d-%d full_between=%d first non-span full slice=%d' % (hits[i]['k'], hits[i]['src_wire'], hits[i]['src_created'], hits[i]['src_gone'], hits[i]['full_between'], firstbad[i]))
