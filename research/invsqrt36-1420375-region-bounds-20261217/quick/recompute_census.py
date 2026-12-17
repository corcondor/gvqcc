"""Cross-lane census: which Toffoli-class products are computed more than once (same function of x on all inputs)
and under which coins.  For every executed CCX/CCZ/CSWAP we hash the product plane (CCX/CCZ: AND of controls,
CCZ includes the third operand; CSWAP: c & (a^b)).  Done for the all-zero, all-one and 4 random outcome vectors.
Output: groups of ops (k) with identical product planes in every vector where both executed; flags groups with
>=2 conditional members (OR-merge / shared-recompute candidates) and conditional members that equal an
unconditional product computed elsewhere (pay-earlier candidates)."""
import sys, json, hashlib, collections
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy

BASE = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/'
pt = {int(k): v for k, v in json.load(open(BASE + 'per_tof.json')).items()}


def run(C, outcomes):
    Q = S.x_planes(C.nq, C.xreg)
    Bb = np.zeros(C.nb + 8, dtype=bool)
    cur = True; stack = []; hm = {k: i for i, k in enumerate(C.hmr)}
    out = {}
    ALL = S.ALL
    for k, (ln, name, a, bb, cond, n) in enumerate(C.ops):
        if name == 'PUSH_CONDITION':
            stack.append(cur); cur = cur and bool(Bb[cond]); continue
        if name == 'POP_CONDITION':
            cur = stack.pop(); continue
        if not (cur and (cond < 0 or Bb[cond])):
            continue
        if name == 'X': Q[a[0]] ^= ALL
        elif name == 'CX': Q[a[1]] ^= Q[a[0]]
        elif name == 'CCX':
            pr = Q[a[0]] & Q[a[1]]
            out[k] = hashlib.blake2b(pr.tobytes(), digest_size=10).digest() if pr.any() else b'zero'
            Q[a[2]] ^= pr
        elif name == 'CCZ':
            pr = Q[a[0]] & Q[a[1]] & Q[a[2]]
            out[k] = hashlib.blake2b(pr.tobytes(), digest_size=10).digest() if pr.any() else b'zero'
        elif name == 'CSWAP':
            d = (Q[a[1]] ^ Q[a[2]]) & Q[a[0]]
            out[k] = hashlib.blake2b(d.tobytes(), digest_size=10).digest() if d.any() else b'zero'
            Q[a[1]] ^= d; Q[a[2]] ^= d
        elif name == 'SWAP':
            t = Q[a[0]].copy(); Q[a[0]] = Q[a[1]]; Q[a[1]] = t
        elif name in ('Z', 'CZ', 'NEG', 'Z_POW'): pass
        elif name in ('HMR', 'R'):
            r = int(outcomes[hm[k]]); Q[a[0]] = 0
            if name == 'HMR': Bb[bb[0]] = bool(r)
        elif name == 'BIT_INVERT': Bb[bb[0]] = not Bb[bb[0]]
        elif name == 'BIT_STORE0': Bb[bb[0]] = False
        elif name == 'BIT_STORE1': Bb[bb[0]] = True
        else: raise RuntimeError(name)
    return out


with heavy('recompute census'):
    C = S.load(BASE + 'parent.kmb')
    vecs = [np.zeros(len(C.hmr), np.uint8), np.ones(len(C.hmr), np.uint8)] + [S.rand_outcomes(C, seed=s) for s in (201, 202, 203, 204)]
    res = [run(C, v) for v in vecs]
ops = {}
for l in open(BASE + 'ops.txt', encoding='utf8'):
    i, t = l.rstrip('\n').split('\t', 1); ops[int(i)] = t
# signature per op: tuple over vectors (None if not executed)
allk = sorted(set().union(*[r.keys() for r in res]))
sig = {k: tuple(r.get(k) for r in res) for k in allk}
# group by hash in each vector, then intersect: two ops are 'same' if equal wherever both executed (and >=1 common)
byhash = collections.defaultdict(set)
for k in allk:
    for vi, h in enumerate(sig[k]):
        if h is not None and h != b'zero':
            byhash[(vi, h)].add(k)
pairs = collections.Counter()
for s in byhash.values():
    s = sorted(s)
    if len(s) > 1 and len(s) < 60:
        for i in range(len(s)):
            for j in range(i + 1, len(s)):
                pairs[(s[i], s[j])] += 1
good = []
for (i, j), c in pairs.items():
    common = [v for v in range(len(res)) if sig[i][v] is not None and sig[j][v] is not None]
    if common and all(sig[i][v] == sig[j][v] for v in common) and c == len(common):
        good.append((i, j, len(common)))
cond = lambda k: pt.get(k, 1.0) < 0.999
print('executed toffoli-class ops:', len(allk), ' identical-product pairs:', len(good))
cc = [g for g in good if cond(g[0]) and cond(g[1])]
cu = [g for g in good if cond(g[0]) != cond(g[1])]
print('pairs with both conditional: %d ; conditional vs unconditional: %d' % (len(cc), len(cu)))
for i, j, n in sorted(cc)[:80]:
    print('CC %5d p=%.3f %-30s | %5d p=%.3f %-30s common=%d' % (i, pt.get(i, 1), ops[i][:30], j, pt.get(j, 1), ops[j][:30], n))
for i, j, n in sorted(cu, key=lambda g: (g[1] - g[0]))[:60]:
    print('CU %5d p=%.3f %-30s | %5d p=%.3f %-30s common=%d' % (i, pt.get(i, 1), ops[i][:30], j, pt.get(j, 1), ops[j][:30], n))
json.dump(dict(cc=cc, cu=cu), open(BASE + 'quick/recompute_census.json', 'w'))
