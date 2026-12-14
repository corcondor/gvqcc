# Build a candidate KMB from one or more VERIFIED full-domain debt decompositions (tspan/qdecomp_*.json).
# For each debt k (top-level HMR q -> b):
#   * the HMR writes a fresh bit bn instead of b, so every later use of b sees 0 (the parent's outcome-0 branch,
#     which is correct by construction), and
#   * the debt (-1)^{v_k(x)} is paid when bn=1 by Clifford gates: Z at clean segment times, CZ at time t, NEG.
import sys, json, re
sys.path.insert(0, "C:/Users/81808/.openclaw/gvqcc/isq36/p1420/tools")
import invsim as S
C = S.load('parent.kmb'); ops = C.ops
files = sys.argv[1].split(','); tag = sys.argv[2]
lines = list(C.lines)
maxbit = max(int(m) for L in lines for m in re.findall(r'\bb(\d+)\b', L))
ins = {}; repl = {}; nb = maxbit
for f in files:
    d = json.load(open(f)); k = d['k']
    ln, name, a, bb, cond, n = ops[k]
    assert name == 'HMR' and cond < 0
    b = bb[0]
    # b must not be written before k (otherwise it would keep a stale value)
    for j in range(k):
        o = ops[j]
        if o[1] in ('HMR', 'BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1') and o[3] and o[3][0] == b:
            raise SystemExit('bit b%d written before op %d at op %d' % (b, k, j))
    nb += 1; bn = nb
    L = lines[ln - 1]
    assert re.search(r'\bb%d\b' % b, L), L
    repl[ln - 1] = re.sub(r'\bb%d\b' % b, 'b%d' % bn, L)
    def put(t, s):
        idx = ops[t][0] - 1 if t < len(ops) else len(lines)
        ins.setdefault(idx, []).append(s)
    for (q, t) in d['Z']: put(t, 'Z q%d if b%d' % (q, bn))
    for (qa, qb) in d['CZ']: put(d['t'], 'CZ q%d q%d if b%d' % (qa, qb, bn))
    for (qa, qb, qc) in d.get('CCZ', []): put(d['t'], 'CCZ q%d q%d q%d if b%d' % (qa, qb, qc, bn))
    if d['const']: put(k + 1, 'NEG if b%d' % bn)
    print('debt op %d: b%d -> b%d, %d Z, %d CZ, %d CCZ, const %s' % (k, b, bn, len(d['Z']), len(d['CZ']), len(d.get('CCZ', [])), d['const']))
out = []
for i, L in enumerate(lines):
    if i in ins: out.extend(ins[i])
    out.append(repl.get(i, L))
if len(lines) in ins: out.extend(ins[len(lines)])
sha = S.build_from_lines(out, 'tspan/%s.kmb' % tag)
print('wrote tspan/%s.kmb' % tag, sha)
