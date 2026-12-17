# mirrormap.py -- link each forward stage (by its HMR outcome bits) to the mirror ops that consume those bits.
import sys, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt')
import fsim
C = fsim.load()
p = json.load(open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/per_tof.json'))
ops = C.ops
paid = [k for k in range(0, 3520) if ops[k][1] in ('CCX', 'CSWAP')]
# stage groups (gap > 12 between paid ops)
groups = []; g = []
prev = -100
for k in paid:
    if k - prev > 12 and g: groups.append(g); g = []
    g.append(k); prev = k
groups.append(g)
# consumers of each classical bit
cons = {}
for k, o in enumerate(ops):
    if o[4] >= 0:
        cons.setdefault(o[4], []).append(k)
    if o[1] in ('BIT_INVERT',) and o[4] >= 0:
        pass
hmr_of = {}
for k, o in enumerate(ops):
    if o[1] == 'HMR':
        hmr_of[o[3][0]] = k
bounds = [g[0] for g in groups] + [3520]
for i, g in enumerate(groups):
    a = (groups[i - 1][-1] + 1) if i else 0
    b = groups[i + 1][0] if i + 1 < len(groups) else 3520
    lo, hi = g[0], b
    bits = [ops[k][3][0] for k in range(g[0], hi) if ops[k][1] == 'HMR']
    mir = []
    for bt in bits:
        for c in cons.get(bt, []):
            if c >= 7436:
                mir.append(c)
    loc = [c for bt in bits for c in cons.get(bt, []) if c < 7436 and ops[c][1] != 'BIT_INVERT']
    print('fwd [%5d..%5d] paid %2d  HMR bits %3d  local-fix ops %3d  mirror consumers %s' % (
        g[0], g[-1], len(g), len(bits), len(loc), ('%d..%d (n=%d)' % (min(mir), max(mir), len(mir))) if mir else '-'))
