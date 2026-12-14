# Are the 33 rotation features (bit-plane of the rotated wire at each Z_POW, as a function of x) real-linearly
# dependent (together with the all-ones vector = global phase)?  An exact dependency would let one rotation be removed
# with the phase unchanged on every input.  Prompted by marginlp_result.json, where the LP moved +-6.96e9 ticks
# between ops 7684 and 7972 without changing the min margin (a near-degenerate direction).
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tools')
import numpy as np
import invsim as S
from heavy import heavy
from fractions import Fraction

C = S.load('parent.kmb')
with heavy('featrank'):
    r = S.replay(C)
    feats = []
    for (k, q, n, pl) in r['zpow']:
        fr = Fraction(n, 1 << 127)
        if fr % Fraction(1, 4) != 0:
            feats.append((k, q, float(fr), pl.copy()))
    del r
NX = S.NX; xs = np.arange(1, NX + 1, dtype=np.int64)
s = (np.floor(np.log2(xs) / 2)).astype(np.int64)
print('features', len(feats))
P = np.stack([f[3] for f in feats])               # packed planes (33, W)
# pairwise equal / complementary, counted exactly over all x
def popcount(a):
    return int(np.unpackbits(a.view(np.uint8)).sum())
lastmask = None
W = P.shape[1]; valid = np.zeros(W * 64, bool); valid[:NX] = True; vmask = np.packbits(valid, bitorder='little').view(np.uint64)
pairs = []
for i in range(len(feats)):
    for j in range(i + 1, len(feats)):
        d = popcount((P[i] ^ P[j]) & vmask); c = popcount(~(P[i] ^ P[j]) & vmask)
        if d < 2000 or c < 2000: pairs.append((feats[i][0], feats[j][0], d, c))
print('near-equal / near-complement pairs (op_i, op_j, #differ, #agree):', pairs)
for (a, b, d, c) in pairs:
    ia = [f[0] for f in feats].index(a); ib = [f[0] for f in feats].index(b)
    diff = np.unpackbits((P[ia] ^ P[ib]).view(np.uint8), bitorder='little')[:NX].astype(bool)
    if d < 2000 and d:
        xd = xs[diff]; print('  %d vs %d differ on %d inputs; by class s:' % (a, b, d), {int(t): int((s[diff] == t).sum()) for t in np.unique(s[diff])}, 'max x', int(xd.max()), 'first', xd[:10].tolist())
# real rank of [features ; ones] on a large random subset of inputs (exact integer arithmetic via float64 is fine: 0/1)
rng = np.random.default_rng(5)
idx = np.sort(rng.choice(NX, 200000, replace=False))
Fm = np.stack([np.unpackbits(f[3].view(np.uint8), bitorder='little')[:NX][idx] for f in feats] + [np.ones(len(idx), np.uint8)]).astype(np.float64)
sv = np.linalg.svd(Fm @ Fm.T, compute_uv=False)
print('singular values of Gram (33 features + ones), smallest 6:', np.sort(sv)[:6])
print('numerical rank:', int((sv > 1e-6 * sv.max()).sum()), 'of', Fm.shape[0])
json.dump(dict(pairs=pairs, sv=sorted(sv.tolist())[:8]), open('lp/featrank.json', 'w'), indent=1)
