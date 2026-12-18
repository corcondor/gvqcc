"""Uncovered capacity-0 run 314 (ops 47669..47702, zero branch).  For every state in the run (state before op k,
k = 47669..47703) list the wires that are determined by the other 35 (exact, all 3,133,452 inputs).
A single-value-absent 35-wire emulation of this schedule needs a determined wire at every state (injectivity:
the held 35 values must determine x).  If some state has none, also test (a) weight-2 kernel vectors z = e_w+e_u
(free linear merge: hold w xor u) and (b) pair fibres r_{w,u} <= 2 (nonlinear 2->1 compression)."""
import sys, os, re, time
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy
P = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/'
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
ops = {}
for l in open(P + 'ops_d1560.txt', encoding='utf8'):
    m = re.match(r'(\d+)\t(\S+)(.*)', l)
    if m: ops[int(m.group(1))] = (m.group(2), [int(x) for x in re.findall(r'\bq(\d+)', m.group(3))])
NQ = C.nq
BIT = [np.uint64(1 << j) for j in range(NQ)]
def fullkey(Q):
    full = np.zeros(S.NX, dtype=np.uint64)
    for j in range(NQ): full |= S.unpack(Q[j]).astype(np.uint64) << np.uint64(j)
    return full
def kernel_hits(srt, z):
    """number of reachable states s with s^z also reachable (= 2 x colliding pairs)"""
    t = srt ^ z
    i = np.searchsorted(srt, t); i[i == len(srt)] = 0
    return int((srt[i] == t).sum())
t0 = time.time()
states = list(range(47669, 47704))
worst = None
with heavy('synth-run314'):
    for c in range(0, len(states), 5):
        chunk = tuple(states[c:c + 5])
        snaps = S.replay(C, outcomes=None, snap_ops=chunk)['snaps']
        for k in chunk:
            Q = snaps.pop(k)
            srt = np.sort(fullkey(Q)); del Q
            assert len(np.unique(srt)) == S.NX, 'state not injective?'
            det = []; clash = {}
            for w in range(NQ):
                h = kernel_hits(srt, BIT[w]) // 2
                clash[w] = h
                if h == 0: det.append(w)
            nm, qs = ops.get(k, ('?', []))
            free_det = [w for w in det if w not in qs]
            print('state before %d (%s %s): determined %s | not used by op: %s | min clash among others: %s' % (
                k, nm, ' '.join('q%d' % q for q in qs), det, free_det,
                sorted((h, w) for w, h in clash.items() if h > 0)[:3]), flush=True)
            if not det and worst is None: worst = (k, srt)
            else: del srt
        del snaps
    print('single-wire pass done %.0fs' % (time.time() - t0), flush=True)
    if worst is not None:
        k, srt = worst
        lin = []
        for a in range(NQ):
            for b in range(a + 1, NQ):
                if kernel_hits(srt, BIT[a] | BIT[b]) == 0: lin.append((a, b))
        print('state before %d: weight-2 kernel vectors (free linear 2->1 merge possible): %d %s' % (k, len(lin), lin[:20]), flush=True)
        good = []; rmin = 99
        for a in range(NQ):
            for b in range(a + 1, NQ):
                key = srt & ~(BIT[a] | BIT[b])
                _, cnt = np.unique(key, return_counts=True)
                r = int(cnt.max()); rmin = min(rmin, r)
                if r <= 2: good.append((a, b, int((cnt == 2).sum())))
        print('state before %d: pairs with fibre r <= 2 (nonlinear 2->1 compression possible): %d %s; min r over pairs %d' % (k, len(good), good[:20], rmin), flush=True)
print('done %.0fs' % (time.time() - t0), flush=True)
