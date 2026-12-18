"""Section 7.2/7.3 of SYNTHESIS.md (light, no replay): read audit of the lead's rebuildable scratch evictions and the
stretch-level min-cost cover.  Inputs: quick/evict_cover_det.json, quick/lifetimes_d1560.json, ops_d1560.txt.
A read of the evicted wire inside its idle span (any op kind, any branch) is 'relocatable' if it is Z/Z_POW, or a
CZ/CCZ whose partners are unmodified on one side (between eviction and read, or between read and rebuild)."""
import json, re, bisect
from collections import Counter
P = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/'
R = json.load(open(P + 'quick/evict_cover_det.json'))
LT = json.load(open(P + 'quick/lifetimes_d1560.json'))
st = [s['first'] for s in LT['stretches']]; idx = {s: i for i, s in enumerate(st)}; ns = len(st)
ops = {}
for l in open(P + 'ops_d1560.txt', encoding='utf8'):
    m = re.match(r'(\d+)\t(\S+)(.*)', l)
    if m: ops[int(m.group(1))] = (m.group(2), [int(x) for x in re.findall(r'\bq(\d+)', m.group(3))], ' if ' in (m.group(3) + ' '))
MOD = {'X': [0], 'CX': [1], 'CCX': [2], 'CSWAP': [1, 2], 'SWAP': [0, 1], 'HMR': [0], 'R': [0]}
modl = {q: [] for q in range(36)}; refl = {q: [] for q in range(36)}
for k in sorted(ops):
    nm, qs, cond = ops[k]
    for q in set(qs): refl[q].append(k)
    if nm in MOD:
        for i in MOD[nm]:
            if i < len(qs): modl[qs[i]].append(k)
def modified_between(q, a, b):
    L = modl[q]; i = bisect.bisect_right(L, a); return i < len(L) and L[i] < b
noncubic = {(28, 9085), (28, 13205), (24, 18232), (29, 18214), (34, 17690), (28, 48263)}
rows = []
for d in R:
    if not d.get('rebuildable'): continue
    q, a, b = d['q'], d['last_touch'], d['next_touch']
    L = refl[q]; i = bisect.bisect_right(L, a); pen = 0.0; nblock = 0
    while i < len(L) and L[i] < b:
        k = L[i]; i += 1
        nm, qs, cond = ops[k]; p = 0.5 if cond else 1.0
        partners = [x for x in qs if x != q]
        if nm in MOD: nblock += 1; pen += p; continue
        if nm in ('Z', 'Z_POW') or not partners: continue
        if all(not modified_between(x, a, k) for x in partners) or all(not modified_between(x, k, b) for x in partners): continue
        nblock += 1; pen += p
    lb = {0: 0, 1: 1}.get(d['cls'], 3 if (q, b) in noncubic else 2)
    ii = sorted(idx[s] for s in d['stretches'])
    rows.append(dict(a=ii[0], b=ii[-1], lb=lb, lbr=lb + pen, q=q, lt=a, nt=b, nblock=nblock, cls=d['cls']))
print('rebuildable', len(rows), 'classes', Counter(r['cls'] for r in rows))
print('non-relocatable reads per instance:', sorted(Counter(min(r['nblock'], 10) for r in rows).items()))
cov = set()
for r in rows: cov.update(range(r['a'], r['b'] + 1))
skip = set(i for i in range(ns) if i not in cov)
print('stretches with no rebuildable scratch value:', sorted(st[i] for i in skip))
for key in ('lb', 'lbr'):
    INF = 10 ** 9; best = [INF] * (ns + 1); best[0] = 0
    for k in range(1, ns + 1):
        if k - 1 in skip: best[k] = min(best[k], best[k - 1])
        for r in rows:
            if r['a'] <= k - 1 <= r['b']: best[k] = min(best[k], best[r['a']] + r[key])
    print(key, 'cover cost (uncovered stretches skipped):', best[ns])
