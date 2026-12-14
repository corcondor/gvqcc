# Replace a debt-payment block by classically controlled Z gates at later clean times (multi-cut linear payment).
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tspan')
from tslib import *
C = S.load('parent.kmb'); ops = C.ops
xs = make_sample()
NW = len(xs) // 64
segs, debts, depth = clean_segments(C, xs)
print('clean segments', len(segs), 'debts', len(debts))
def decompose(k, after=None, before=None):
    """express debt v_k as const XOR sum of clean segments usable strictly after op `after` (default k)."""
    after = k if after is None else after
    q, v = debts[k]
    B = Basis(NW)
    ALL = np.full(NW, np.uint64(0xFFFFFFFFFFFFFFFF))
    vecs = [('const', None, None, None)]
    B.add(ALL, 0)
    for s in segs:
        lo = max(s['t1'], after) + 1; hi = s['t2']
        if before is not None: hi = min(hi, before)
        # need a top-level insertion point in (lo-1 .. hi]: insert before op t, t in [lo, hi]
        pts = [t for t in range(lo, hi + 1) if depth[t] == 0 and (t >= len(ops) or ops[t][4] < 0 or True)]
        if not pts: continue
        vecs.append(('seg', s['q'], pts[0], s))
        B.add(s['v'], len(vecs) - 1)
    r, c = B.reduce(v, True)
    if r.any(): return None
    terms = [vecs[i] for i in range(len(vecs)) if (c >> i) & 1]
    return terms
if __name__ == '__main__':
    k = int(sys.argv[1]); blk = (int(sys.argv[2]), int(sys.argv[3]))   # op range [a, b] of block to delete (inclusive)
    bit = ops[k][3][0]
    terms = decompose(k, after=blk[1])
    if terms is None:
        print('not in span after block'); sys.exit(1)
    print('terms', [(t[0], t[1], t[2]) for t in terms])
    ins = {}
    for t in terms:
        if t[0] == 'const': ins.setdefault(blk[1] + 1, []).append('NEG if b%d' % bit)
        else: ins.setdefault(t[2], []).append('Z q%d if b%d' % (t[1], bit))
    lines = list(C.lines)
    dele = set(ops[j][0] - 1 for j in range(blk[0], blk[1] + 1))
    insert_at = {ops[t][0] - 1 if t < len(ops) else len(lines): v for t, v in ins.items()}
    out = []
    for i, L in enumerate(lines):
        if i in insert_at: out.extend(insert_at[i])
        if i in dele: continue
        out.append(L)
    if len(lines) in insert_at: out.extend(insert_at[len(lines)])
    tag = sys.argv[4] if len(sys.argv) > 4 else 'cand'
    sha = S.build_from_lines(out, 'tspan/%s.kmb' % tag)
    print('wrote tspan/%s.kmb' % tag, sha)
