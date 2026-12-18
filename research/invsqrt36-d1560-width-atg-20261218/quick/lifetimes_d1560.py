"""Width (35-wire) feasibility probe for D1560.
For every capacity-0 stretch (proven: all 36 wire values + 1 affinely independent), list the wires that are
NOT touched (neither read nor written) during the whole stretch: those hold 'parked' values that a 35-wire
schedule could evict before the stretch and recompute after it.  For each parked wire we also report when its
value was last written and when it is next touched, and the paid ops executed in between (an upper bound on what
recomputing it from scratch could need is the paid that produced it; a lower bound is 1 if it is non-affine).
Greedy cover: one evicted value can serve several consecutive stretches if it stays parked across all of them."""
import sys, os, json, re
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))
import invsim as S
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'capacity_d1560_zero.json')))
runs = D['runs_capacity0']
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
# executed op list in the zero branch, with the wires each touches
touch = []          # (k, name, qubits)
def hook(k, qs, Q):
    touch.append((k, C.ops[k][1], tuple(qs)))
S.replay(C, outcomes=None, hook=hook)
ks = [t[0] for t in touch]
pos = {k: i for i, k in enumerate(ks)}
# per-op qubit lists from the text form (hook qs = written wires; we also need read wires)
L = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ops_d1560.txt'), encoding='utf8').read().split('\n')
opq = {}
for l in L:
    m = re.match(r'(\d+)\t(\S+)(.*)', l)
    if not m: continue
    k = int(m.group(1)); qs = [int(x) for x in re.findall(r'\bq(\d+)', m.group(3))]
    opq[k] = (m.group(2), qs)
PAID = ('CCX', 'CCZ', 'CSWAP')
exec_ops = [(k, opq[k][0], opq[k][1]) for k in ks if k in opq]
idx_of = {k: i for i, (k, _, _) in enumerate(exec_ops)}
nq = 36
# last-touch / next-touch arrays per wire over executed ops
n = len(exec_ops)
last = np.full((n, nq), -1, dtype=np.int64); nxt = np.full((n, nq), n, dtype=np.int64)
cur = [-1] * nq
for i, (k, nm, qs) in enumerate(exec_ops):
    for q in qs: cur[q] = i
    last[i] = cur
cur = [n] * nq
for i in range(n - 1, -1, -1):
    k, nm, qs = exec_ops[i]
    nxt[i] = cur
    for q in qs: cur[q] = i
paidcum = np.cumsum([1 if nm in PAID else 0 for (_, nm, _) in exec_ops])
xreg = set(C.xreg) if hasattr(C, 'xreg') else set(range(22))
res = []
for (a, b, cnt) in runs:
    ia, ib = idx_of.get(a), idx_of.get(b)
    if ia is None or ib is None: continue
    touched = set()
    for i in range(ia, ib + 1): touched.update(exec_ops[i][2])
    parked = [q for q in range(nq) if q not in touched]
    info = []
    for q in parked:
        lw = int(last[ia][q]); nt = int(nxt[ib][q])
        info.append(dict(q=q, x=(q in xreg), last_touch=(exec_ops[lw][0] if lw >= 0 else None),
                         next_touch=(exec_ops[nt][0] if nt < n else None),
                         idle_ops=int(nt - lw - 1), paid_inside_idle=int(paidcum[min(nt, n - 1)] - (paidcum[lw] if lw >= 0 else 0))))
    res.append(dict(first=a, last=b, n_cap0=cnt, n_touched=len(touched), parked=info))
# summary
nopark = [r for r in res if not any(not p['x'] for p in r['parked'])]
print('capacity-0 stretches:', len(res), '| with NO parked scratch wire:', len(nopark))
print('stretches with no parked wire at all (incl. input wires):', sum(1 for r in res if not r['parked']))
# greedy: a single scratch value parked across consecutive stretches
cover = []
i = 0
while i < len(res):
    best = None
    for p in res[i]['parked']:
        if p['x']: continue
        j = i
        while j + 1 < len(res) and any(pp['q'] == p['q'] and pp['last_touch'] == p['last_touch'] for pp in res[j + 1]['parked']):
            j += 1
        if best is None or j > best[1]: best = (p['q'], j, p)
    if best is None:
        cover.append((res[i]['first'], res[i]['last'], None)); i += 1
    else:
        cover.append((res[i]['first'], res[res.index(res[best[1]])]['last'], best[0])); i = best[1] + 1
print('greedy evictions needed (one parked scratch value per group of stretches):', len(cover))
print('groups with no parked scratch wire (need a deeper rewrite):', sum(1 for c in cover if c[2] is None))
json.dump(dict(stretches=res, cover=cover), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lifetimes_d1560.json'), 'w'), indent=1)
for r in res[:60]:
    sp = [p for p in r['parked'] if not p['x']]
    print('%6d-%6d cap0=%3d touched=%2d parked_scratch=%s parked_x=%d' % (r['first'], r['last'], r['n_cap0'], r['n_touched'],
          [(p['q'], p['last_touch'], p['next_touch'], p['paid_inside_idle']) for p in sp][:4], sum(1 for p in r['parked'] if p['x'])))
