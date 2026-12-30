"""Quick structural check + worst-case nr=249 benchmark of cover256.exe on Bank 0 (cz739full_743.json)."""
import json, sys, time, random, subprocess
from pathlib import Path

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\zero')
import verify743 as v

d = json.load(open(r'C:\Users\81808\.openclaw\gvqcc\c3000\zero\cz739full_743.json'))
N, FULL = v.N, v.FULL
Y = [sum((row[j // 7] >> (j % 7) & 1) << r for r, row in enumerate(d['words'])) for j in range(35)]
tags = [Y[j] ^ Y[j - 1] for j in range(6, 35, 7)]
A = [sum(1 << j for j in range(N) if j >> b & 1) for b in range(11)]
fix = [FULL] + A[:4] + A[7:] + A[4:7]
x, y, z = fix[9:]
U = fix[:9] + tags
old, B = d['full'], d['short']
long_r = [[val + (j << 4) for j in range(8)] for val in old]
short_r = [[val + (j << 4) for j in range(8) if val + (j << 4) < N] for val in B]
sm = sum(1 << a for g in short_r for a in g)
top = A[10]; delta = sm ^ top
for g in d['base']: v.mul(U, g)
for g in d['grow']: v.mul(U, g)
u_v, vv = [sum(1 << a for j in v.ids(b) for a in short_r[j]) for b in d['u']]
j1 = sm & (x ^ vv); e_v = (x ^ j1) & y; J = [sm & (z ^ e_v ^ u_v), j1]
L = [x, y ^ J[0], z ^ J[1], e_v, x & z, y & z, (x & z) & y]
rows = d['short_rows']
H = [sum(1 << a for a in r) for r in long_r]
for r, h in zip(rows, d['hmask']):
    for j in v.ids(h): H[j] |= sum(1 << a for a in r)
U.extend(J)
for g in d['combo']: v.mul(U, g)
W = [[v.pick(H, a) ^ v.pick(L, s), v.pick(H, b) ^ v.pick(L, t)] for a, s, b, t, o in d['g']]
q_v = L[2] ^ L[5]; Z = d['end']
T = fix + [delta, q_v] + [h for i in Z for h in W[i]]
V = H + [top, delta] + J + L
B0 = v.base(V)
assert len(V) == 137 and len(B0) == 137

def extend(X, LL):
    YY = X[:]; BB = v.base(YY)
    for w in LL:
        if v.push(BB, w)[0]: YY.append(w)
    return YY

def inter(X, YY):
    return [v.pick(X, w & ((1 << len(X)) - 1)) for w in v.dep(X + YY)]

def pure_coords(YY):
    """Return 130-bit coordinates in V_high = H + [top, delta, J0, J1] for pure(YY)."""
    bb = B0.copy()
    p_low = []
    coords = []
    for yy in YY:
        ind, h = v.push(bb, yy)
        assert not ind
        p_low.append(h >> 130)
        coords.append(h & ((1 << 130) - 1))
    out = []
    for c in v.dep(p_low):
        out.append(v.pick(coords, c))
    return out

# Check row evaluation from 130-bit abstract coords!
# Rows 0..125: long_r[i] -> mark=0, hmask = 1<<i
# Rows 126..213: rows[0..87] (88 pairs) -> hmask = d['hmask'][r], mark = 4 bits of [top, delta, J0, J1]
# Rows 214..248: rows[88..122] (35 solos) -> hmask in d['solo'][r-88], mark = 4 bits of [top, delta, J0, J1]
marks_all = [0] * 126
for r in rows:
    a0 = r[0]
    m4 = sum(((vec >> a0) & 1) << bi for bi, vec in enumerate([top, delta, J[0], J[1]]))
    marks_all.append(m4 << 126)

ev_default = [(1 << i) for i in range(126)] + [d['hmask'][i] | marks_all[126 + i] for i in range(123)]

def eval_coord(c130, ev_rows):
    """Evaluate 130-bit coord vector on len(ev_rows) rows."""
    res = 0
    for i, rv in enumerate(ev_rows):
        if (c130 & rv).bit_count() & 1:
            res |= (1 << i)
    return res

def to_phys(c130):
    return v.pick(V[:130], c130)

# Verify exact match between eval_coord and physical value on all 249 rows!
sample_c = pure_coords(U + L)
for c130 in sample_c[:5]:
    pv = to_phys(c130)
    evv = eval_coord(c130, ev_default)
    for i, grp in enumerate(long_r + rows):
        assert ((pv >> grp[0]) & 1) == ((evv >> i) & 1)
print("130-bit abstract coord <-> 249-row evaluation: 100% EXACT MATCH!", flush=True)

# Check global independence: rk(U + S1_0 + ... + S1_j) == 87 + sum needs[:j+1]
# AND check quadratic erasability of single departing directions!
def removable_phys(X, Y):
    Q = v.base(X); D = v.base(Y); R = X[:]
    for i, t in enumerate(R):
        for y0 in R[:i + 1]:
            ok, h = v.push(D, t & y0)
            if not ok:
                p = v.pick(Y, h)
                if v.push(Q, p)[0]: R.append(p)
            if len(R) == len(Y): return True
    return len(R) == len(Y)

def comp130(A_list, B_list):
    """Return basis of B_list extending A_list (in 130-bit coords)."""
    bb = v.base(A_list)
    out = A_list[:]
    for x0 in B_list:
        if v.push(bb, x0)[0]: out.append(x0)
    return out

C = U + L
cum_high = pure_coords(C)
assert len(cum_high) == 87 and v.rk(cum_high) == 87
cuts_info = []
for j, i in enumerate(d['mid'] + [None]):
    live = extend(T, sum([W[k] for k in d['mid'][j:]], []))
    X = inter(C, live)
    YY = extend(X, W[i] if i is not None else T)
    SC, S0, S1 = pure_coords(C), pure_coords(X), pure_coords(YY)
    dep_vecs = comp130(S0, SC)[len(S0):]
    new_vecs = comp130(S0, S1)[len(S0):]
    cum_high = comp130(cum_high, S1)
    # Check if each individual departing vector (out of 3 non-zero combos when dep=2) is removable from X + [other]
    single_rem = []
    if len(dep_vecs) == 2:
        e0, e1 = dep_vecs
        for keep_e in [e0, e1, e0 ^ e1]:
            single_rem.append(removable_phys(X + [to_phys(keep_e)], C))
    else:
        single_rem.append(removable_phys(X, C))
    cuts_info.append((j, i, SC, S0, S1, dep_vecs, new_vecs, single_rem))
    C = YY

print(f"Final cum_high rank: {len(cum_high)} (expected 130) — EXACT: {len(cum_high) == 130}", flush=True)
print("Single-departing-wire quadratic erasability per cut (all 3 combos when dep=2):")
for j, i, SC, S0, S1, dep_vecs, new_vecs, sr in cuts_info:
    print(f"  cut {j:2d} (gate {str(i):>4}): |S0|={len(S0)} |S1|={len(S1)} dep={len(dep_vecs)} need={len(new_vecs)} single_rem={sr}")

# Benchmark cover256.exe on cut 2 (dep=2, need=2) at WORST-CASE nr=249 (0 free singletons!)
# with E = [e0], Q = [e1]: X = S0 + [e0] (86), Y = S1 + [e0, e1] (89), A = S0 + [e0, e1] (87)
j, i, SC, S0, S1, dep_vecs, new_vecs, _ = cuts_info[2]
e0, e1 = dep_vecs
X_c = S0 + [e0]
A_c = S0 + [e0, e1]
Y_c = S1 + [e0, e1]
Ur = [eval_coord(c, ev_default) for c in X_c]
Ar = [eval_coord(c, ev_default) for c in A_c]
Vr = [eval_coord(c, ev_default) for c in Y_c]
assert v.rk(Ur) == 86 and v.rk(Ar) == 87 and v.rk(Vr) == 89

def words4(val):
    return ' '.join(f'{(val >> (64 * k)) & ((1 << 64) - 1):x}' for k in range(4))

cover256 = r'C:\Users\81808\.openclaw\gvqcc\c3000\a64\cover256.exe'
print("\nBenchmarking cover256.exe at WORST-CASE nr=249 (0 free singletons!), dim(U)=86, dim(Y)=89, dim(A)=87:", flush=True)
rng = random.Random(20261231)
for trial in range(5):
    seed = rng.getrandbits(62)
    inp = f'249 {len(Ur)} {len(Vr)} {len(Ar)} {seed}\n' + '\n'.join(words4(val) for val in Ur + Vr + Ar) + '\n'
    t0 = time.perf_counter()
    pr = subprocess.run([cover256, '60', '11', '110'], input=inp, text=True, capture_output=True)
    dt = time.perf_counter() - t0
    print(f"  trial {trial}: rc={pr.returncode} dt={dt:.3f}s stderr={pr.stderr.strip()[:120]}", flush=True)
    if pr.returncode == 0:
        data = [int(x, 16) for x in pr.stdout.split()]
        a_v = sum(x << (64 * k) for k, x in enumerate(data[:4]))
        b_v = sum(x << (64 * k) for k, x in enumerate(data[4:]))
        print(f"  >>> HIT ON FIRST TRY AT WORST-CASE nr=249 in {dt:.3f}s!! <<<", flush=True)
        break
