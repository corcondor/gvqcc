# srch23.py -- exhaustive search: can block [A,B) (in-place map on its touched wires) be computed with m ANDs?
# Necessary condition (span): all ANDs lie in V = span(1, inputs, outputs) restricted to the reachable points.
import sys, json, itertools, time
A = int(sys.argv[1]); B = int(sys.argv[2]); M = int(sys.argv[3])
d = json.load(open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/blk_%d_%d.json' % (A, B)))
touched = d['touched']; table = {int(k): v for k, v in d['table'].items()}
pts = sorted(table)
NP = len(pts)
FULL = (1 << NP) - 1
def tt_bit(i, which):
    v = 0
    for j, p in enumerate(pts):
        src = p if which == 'in' else table[p]
        if (src >> i) & 1: v |= 1 << j
    return v
ins = [tt_bit(i, 'in') for i in range(len(touched))]
outs = [tt_bit(i, 'out') for i in range(len(touched))]
ins = [f for f in ins if f]            # ancilla inputs are 0 on all reachable points
def basis_add(basis, f):
    # basis: dict pivot->vector (reduced); returns reduced f
    for p, v in basis.items():
        if (f >> p) & 1: f ^= v
    return f
def make_basis(vecs):
    basis = {}
    for f in vecs:
        f = basis_add(basis, f)
        if f:
            p = f.bit_length() - 1
            for q in list(basis):
                if (basis[q] >> p) & 1: basis[q] ^= f
            basis[p] = f
    return basis
B0 = make_basis([FULL] + ins)
BV = make_basis([FULL] + ins + outs)
print('points', NP, 'dim(1,in)', len(B0), 'dim V', len(BV), 'needed ANDs >=', len(BV) - len(B0))
def inspan(basis, f): return basis_add(basis, f) == 0
def span_elems(gens):
    el = [0]
    for g in gens:
        el = el + [e ^ g for e in el]
    return el
sols = []
t0 = time.time()
def rec(gens, ands, depth):
    if len(make_basis(gens)) == len(BV):
        sols.append(list(ands)); return True
    if depth == M: return False
    el = span_elems(gens)
    bb = make_basis(gens)
    seen = set(); found = False
    for i in range(len(el)):
        for j in range(i + 1, len(el)):
            pr = el[i] & el[j]
            if pr in seen: continue
            seen.add(pr)
            if not inspan(BV, pr) or inspan(bb, pr): continue
            if rec(gens + [pr], ands + [(el[i], el[j], pr)], depth + 1):
                found = True
                if len(sols) >= 50: return True
    return found
gens0 = [FULL] + ins
rec(gens0, [], 0)
print('solutions found', len(sols), '%.1fs' % (time.time() - t0))
json.dump(dict(pts=pts, ins=ins, outs=outs, sols=sols), open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_isqrt/srch_%d_%d_m%d.json' % (A, B, M), 'w'))
for s in sols[:5]:
    print([(hex(a), hex(b)) for a, b, _ in s])
