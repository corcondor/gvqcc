"""Check why b11_208_out stage 3 idx=1 had dim(quad(Ur))=256/257:
Find the EXACT colliding row pair (or linear dependency in quad(Ur)) and check if another root in roots[s] fixes it!
"""
import sys
from pathlib import Path
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\arithmetic')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\a64')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\overwrite')
import carry1062 as c1062

SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch')
out_dir = SCRATCH / 'b11_208_out'

z = c1062.load_case(11, 'b1059_11b/u92')
c1062.tr.oldpath = lambda k: c1062.D / 'b1059_11b/u92'
c1062.bind()
tr = c1062.tr
c, d, o, h, e, t, marks, roots = c1062.ang.loadset(c1062.D / 'b1059_11b/u92', out_dir)
plan = c.plans

j = 3
held, keep, target, begin, V = plan[j]
U = begin[:]
for i, tri in enumerate(h.get(j, [])):
    U.append(tr.direction(tr.adjusted(tri, tr.stage_target(t, j, i)), U, V, e.get(j, []) if i == 0 else []))
E, Q = c1062.ang.choices(c, plan, j, 1, U, e)[0]
X = U + E; A = X + Q; Y = V + E + Q
ev = [marks[i] | (roots[i][0] if i in roots else p) for i, p in enumerate(c.P)]

# Check which rows have identical eval on X (91 vectors)!
sigs = {}
for i, rv in enumerate(ev):
    sg = tr.vecdot(X, rv)
    sigs.setdefault(sg, []).append(i)
dups = {sg: idxs for sg, idxs in sigs.items() if len(idxs) > 1}
print("Exact duplicate rows on X (stage 3 idx=1):", dups)
# Check which singletons still have >1 root!
multi = {i: len(vs) for i, vs in roots.items() if len(vs) > 1}
print("Singletons with >1 root:", multi)
# Check if quad(X) rank is 258/259 on ALL 259 rows, and find the dual parity check vector (orthogonal to quad(X))!
Ur = [tr.vecdot(ev, z0) for z0 in X]
b = {}
for a_i in range(len(Ur)):
    for b_i in range(a_i + 1):
        x = Ur[a_i] & Ur[b_i]
        while x:
            p = x.bit_length() - 1
            if p not in b: b[p] = x; break
            x ^= b[p]
missing_piv = [p for p in range(len(ev)) if p not in b]
print(f"Full 259-row dim(quad(X)) = {len(b)}/259, missing pivot(s) = {missing_piv}")
# Find the exact null vector(s) of quad(X) (rows whose XOR vanishes on ALL products in X)!
# Compute transpose nullspace via RREF!
rows_q = []
for i in range(len(ev)):
    # row i indicator
    pass
# Better: eliminate all pivots in b upward to get exact linear dependency on columns!
pivs = sorted(b.keys())
red = dict(b)
for p in reversed(pivs):
    v0 = red[p]
    for q in pivs:
        if q < p and ((v0 >> q) & 1):
            v0 ^= red[q]
    red[p] = v0
for mp in missing_piv:
    supp = [mp] + [p for p in pivs if (red[p] >> mp) & 1]
    print(f"  Exact quad(X) null-support (size {len(supp)}): rows={supp}, is_single={[r in roots for r in supp]}, root_lens={[len(roots[r]) if r in roots else 0 for r in supp]}")
    for r in supp:
        print(f"    row {r}: len(c.rows[r])={len(c.rows[r])}, addrs={c.rows[r]}")
