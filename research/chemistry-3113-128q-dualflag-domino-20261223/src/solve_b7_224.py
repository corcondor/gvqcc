import sys, os, random, time, pickle, subprocess
from pathlib import Path

os.chdir(r"C:\Users\81808\.openclaw\gvqcc\research\gdrive_1b2BIJ\extracted\ANGLE\Validation")
sys.path.insert(0, r"C:\Users\81808\.openclaw\gvqcc\research\gdrive_1b2BIJ\extracted\ANGLE\Research\Width")
sys.path.insert(0, r"C:\Users\81808\.openclaw\gvqcc\research\gdrive_1b2BIJ\extracted\ANGLE\Research\Bank8")
import model
V9_DIR = Path(r"C:\Users\81808\.openclaw\gvqcc\research\gdrive_1b2BIJ\extracted\ANGLE\dfthcsos")
model.load = lambda k: model.NativeKMB.read(V9_DIR / f"angle_k_{k}.kmb")
from inner import *
from rebuild import addresses, word, N as N1219, preparekill, span, reduce as red_r

SCR = Path(r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch")
TARGET_EXE = str(SCR / "target_step_omp.exe")
SOLVE_S2 = str(SCR / "solve_s2_omp.exe")

BANK = int(sys.argv[1]) if len(sys.argv) > 1 else 7
SEED_START = int(sys.argv[2]) if len(sys.argv) > 2 else 1
t0 = time.time()
N = 1219; MALL = (1 << N) - 1
wk = getwords(BANK); wp = getwords(BANK - 1)
dk = [wk[i] ^ wp[i] for i in range(35)]
data30 = [dk[i] for i in range(35) if i % 7 < 6]
tags = [wk[i*7 + 5] ^ wk[i*7 + 6] for i in range(5)]
assert tags == [wp[i*7 + 5] ^ wp[i*7 + 6] for i in range(5)]

a_bits = [sum(((a >> b) & 1) << a for a in range(N)) for b in range(11)]
B_hi = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7]] + tags
p1_mask = 9  # 1 ^ a_3 -> 136 f8, 8 s4, 48 s2, 3 s1, nr = 195, k_q = 0 -> dimH = 139 -> 224 PAID @ 128Q!!
lin_p1 = 0
for i in range(len(B_hi)):
    if (p1_mask >> i) & 1: lin_p1 ^= B_hi[i]
p1_1219 = a_bits[10] & lin_p1
p2_1219 = p1_1219 & a_bits[5]
p3_1219 = p1_1219 & a_bits[6]

rm = {}
for a in range(N):
    hi = a & ~((1 << 4) | (1 << 5) | (1 << 6))
    v1 = (p1_1219 >> a) & 1
    v2 = (p2_1219 >> a) & 1
    v3 = (p3_1219 >> a) & 1
    lo = ((a >> 4) & 1) | ((((a >> 5) & 1) ^ v2) << 1) | ((((a >> 6) & 1) ^ v3) << 2)
    rm.setdefault((hi, v1, v2, v3), {})[lo] = a

sorted_items = sorted(rm.items(), key=lambda it: ({8: 0, 4: 1, 2: 2, 1: 3}[len(it[1])], it[0]))
rows = [d for _, d in sorted_items]
nr = len(rows)
n_f8, n_s4, n_s2, n_s1 = 136, 8, 48, 3
assert (sum(len(d)==8 for d in rows), sum(len(d)==4 for d in rows), sum(len(d)==2 for d in rows), sum(len(d)==1 for d in rows)) == (n_f8, n_s4, n_s2, n_s1)
print(f"=== BANK {BANK} (1-gate 9: {n_f8} f8, {n_s4} s4, {n_s2} s2, {n_s1} s1, nr={nr}, 224 PAID @ 128Q) ===", flush=True)

M_f8 = []
for r in range(n_f8):
    d = rows[r]; row210 = 0
    for j in range(30):
        v0 = (data30[j] >> d[0]) & 1
        for lo in range(1, 8):
            if (((data30[j] >> d[lo]) & 1) ^ v0):
                row210 |= (1 << (7*j + (lo - 1)))
    M_f8.append(row210)
diffs = [r ^ M_f8[0] for r in M_f8[1:]]
V_perp = orth(diffs, 210)

def zero_on_pts(V_space, pts_1based):
    B = {}; ker = []
    for idx, p in enumerate(V_space):
        img = 0; bit = 0
        for lo in pts_1based:
            for j in range(30):
                if (p >> (7*j + lo - 1)) & 1: img |= (1 << bit)
                bit += 1
        r, cm = red(B, img, 1 << idx, add=True)
        if r == 0: ker.append(apply(V_space, cm))
    return ker

Z_67 = zero_on_pts(V_perp, [6, 7])
Z_45 = zero_on_pts(V_perp, [4, 5])

def eval_p_at_pt(P_list, pt7):
    res = []
    for p in P_list:
        v30 = 0
        for j in range(30):
            if (((p >> (7*j)) & 0x7f) & pt7).bit_count() & 1: v30 |= (1 << j)
        res.append(v30)
    return res

def solve_gf2(A_rows, b_bits, n_vars):
    piv = {}
    for row, rhs in zip(A_rows, b_bits):
        r = row; y = rhs
        while r:
            bl = r.bit_length()
            if bl in piv: pr, py = piv[bl]; r ^= pr; y ^= py
            else: piv[bl] = (r, y); break
        else:
            if y: return None, None
    rref = {}
    for c in sorted(piv.keys()):
        r, y = piv[c]
        for c2 in list(rref.keys()):
            if (r >> (c2 - 1)) & 1:
                r2, y2 = rref[c2]; r ^= r2; y ^= y2
        rref[c] = (r, y)
    x0 = 0
    for c, (r, y) in rref.items():
        if y: x0 |= (1 << (c - 1))
    piv_set = {c - 1 for c in rref.keys()}
    nulls = []
    for f in range(n_vars):
        if f in piv_set: continue
        v = 1 << f
        for c, (r, _) in rref.items():
            if (r >> f) & 1: v |= (1 << (c - 1))
        nulls.append(v)
    return x0, nulls

def to_rows(v1219, m_rows): return sum((((v1219 >> rows[r][0]) & 1) << r) for r in range(m_rows))
fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
fix14_f8 = [to_rows(v, n_f8) for v in fix14_1219]
fix14_144 = [to_rows(v, n_f8 + n_s4) for v in fix14_1219]
fix14_195 = [to_rows(v, nr) for v in fix14_1219]

def eval_vec(xv, hu_f8, hv_f8, coeff_H_f8):
    hu = sum((((hu_f8[i] & xv).bit_count() & 1) << i) for i in range(95))
    hv = sum((((hv_f8[i] & xv).bit_count() & 1) << i) for i in range(95))
    cH = sum((((coeff_H_f8[j] & xv).bit_count() & 1) << j) for j in range(30))
    return hu, hv, cH

def call_solve_s2(U_free, hv_K_list, cH_K_list, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=4000000, seed=1):
    hu0, hv0, cH0 = eval_vec(x0, hu_f8, hv_f8, coeff_H_f8)
    U_eval = [eval_vec(u, hu_f8, hv_f8, coeff_H_f8) for u in U_free]
    nU = len(U_free); nK = len(hv_K_list)
    M64 = (1 << 64) - 1
    lines = [f"{nU} {nK} {max_trials} {seed:x}"]
    lines.append(f"{tgt0:x} {hu0 & M64:x} {hu0 >> 64:x} {hv0 & M64:x} {hv0 >> 64:x} {cH0:x}")
    lines.append(" ".join(f"{t:x}" for t in tms))
    for hu, hv, cH in U_eval:
        lines.append(f"{hu & M64:x} {hu >> 64:x} {hv & M64:x} {hv >> 64:x} {cH:x}")
    for hv, cH in zip(hv_K_list, cH_K_list):
        lines.append(f"{hv & M64:x} {hv >> 64:x} {cH:x}")
    p = subprocess.run([SOLVE_S2], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    m_hex, cm_hex = p.stdout.decode().strip().split()
    return int(m_hex, 16), int(cm_hex, 16)

def call_target_step(U_vecs, P_checks, Q_checks, n_bits, max_trials=5000000, seed=42):
    d = len(U_vecs); m = len(P_checks); q = len(Q_checks)
    assert m <= 128 and q <= 64 and d <= 128
    piP = [sum((((p >> b) & 1) << pi) for pi, p in enumerate(P_checks)) for b in range(n_bits)]
    piQ = [sum((((qc >> b) & 1) << qi) for qi, qc in enumerate(Q_checks)) for b in range(n_bits)]
    M64 = (1 << 64) - 1
    lines = [f"{d} {m} {max_trials} {seed:x}"]
    for i in range(d):
        lines.append(" ".join(f"{apply(piP, U_vecs[i] & U_vecs[j]) & M64:x} {apply(piP, U_vecs[i] & U_vecs[j]) >> 64:x}" for j in range(d)))
    for i in range(d):
        lines.append(" ".join(f"{apply(piQ, U_vecs[i] & U_vecs[j]):x}" for j in range(d)))
    p = subprocess.run([TARGET_EXE], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    out_s = p.stdout.decode().strip()
    if not out_s: return None
    toks = out_s.split()
    if len(toks) < 4: return None
    return (int(toks[0], 16) | (int(toks[1], 16) << 64)), (int(toks[2], 16) | (int(toks[3], 16) << 64))

# Loop over Stage 0 seeds until Stage 1A (k_q=0) passes AND fix17-mod ISD finds min_m0 <= 31!
lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]

def gen_cands_stage0(P_list, rng, only_lo123=False):
    P_at = {pt: eval_p_at_pt(P_list, pt) for pt in range(1, 128)}
    cands = []
    for pu in [8, 16, 24, 32, 64, 96]:
        eq_u = P_at[pu]
        for pv in range(1, 128):
            if pv == pu: continue
            if only_lo123 and not (pv & 7): continue
            for t in orth(list(eq_u) + P_at[pv], 30):
                w1 = sum((pu << (7*j)) for j in ids(t))
                w2 = sum((pv << (7*j)) for j in ids(t))
                cands.append((pu, pv, t, w1, w2))
    rng.shuffle(cands)
    return sorted(cands, key=lambda c: (0 if (c[1] & 7) and not (c[0] & c[1]) else (1 if (c[1] & 7) else 2)))

stage0_ok = False
for seed_try in range(SEED_START, SEED_START + 200):
    rng = random.Random(seed_try)
    # Dual-Flag Stage 0: P_base = PA(10) + PB(10), P_big = PA(12) + PB(10) (s=(2,0) in Z_67)!
    # Phase A: 63 gates orthogonal to P_big -> forces 2 exact syzygies strictly inside Phase B (first_32)!
    # Phase B: 32 gates completing P_base -> rk(fix14 + first_32) = 76 (d_ov = 2) -> k0 = 28, EXACT peak = 99 (128Q)!
    PA = [apply(Z_67, rng.randrange(1, 1 << len(Z_67))) for _ in range(12)]
    PB = [apply(Z_45, rng.randrange(1, 1 << len(Z_45))) for _ in range(10)]
    P_base = PA[:10] + PB[:10]; P_big = PA + PB
    if rank(P_big) != 22: continue
    B_W = {}; gates_A = []
    for pu, pv, t, w1, w2 in gen_cands_stage0(P_big, rng, only_lo123=True):
        if red(B_W, w1)[0] == 0: continue
        B_tmp = dict(B_W); add(B_tmp, w1)
        if red(B_tmp, w2)[0] != 0:
            add(B_W, w1, 1 << (2*len(gates_A)))
            add(B_W, w2, 1 << (2*len(gates_A) + 1))
            gates_A.append((pu, pv, t))
            if len(gates_A) == 63: break
    if len(gates_A) < 63:
        n_non = 0
        for pu, pv, t, w1, w2 in gen_cands_stage0(P_big, rng, only_lo123=False):
            if not (pv & 7) and n_non >= 5: continue
            if red(B_W, w1)[0] == 0: continue
            B_tmp = dict(B_W); add(B_tmp, w1)
            if red(B_tmp, w2)[0] != 0:
                add(B_W, w1, 1 << (2*len(gates_A)))
                add(B_W, w2, 1 << (2*len(gates_A) + 1))
                gates_A.append((pu, pv, t))
                if not (pv & 7): n_non += 1
                if len(gates_A) == 63: break
    if len(gates_A) != 63: continue
    gates_B = []
    for pu, pv, t, w1, w2 in gen_cands_stage0(P_base, rng, only_lo123=False):
        if red(B_W, w1)[0] == 0: continue
        B_tmp = dict(B_W); add(B_tmp, w1)
        if red(B_tmp, w2)[0] != 0:
            idx = 63 + len(gates_B)
            add(B_W, w1, 1 << (2*idx))
            add(B_W, w2, 1 << (2*idx + 1))
            gates_B.append((pu, pv, t))
            if len(gates_B) == 32: break
    if len(gates_B) != 32: continue
    gates = gates_A + gates_B
    C_lo = 0
    for pu, pv, t in gates:
        and_uv = pu & pv
        if and_uv: C_lo ^= sum((and_uv << (7*j)) for j in ids(t))
    coeff_L = M_f8[0] ^ C_lo
    hu_f8 = [0] * 95; hv_f8 = [0] * 95
    for r in range(n_f8):
        rem, mask = red(B_W, M_f8[r] ^ coeff_L ^ C_lo)
        assert rem == 0
        for i in range(95):
            if (mask >> (2*i)) & 1: hv_f8[i] |= (1 << r)
            if (mask >> (2*i + 1)) & 1: hu_f8[i] |= (1 << r)
    coeff_H_f8 = [0] * 30
    for r in range(n_f8):
        a0 = rows[r][0]
        val = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
        for i in range(95):
            if ((hu_f8[i] >> r) & 1) and ((hv_f8[i] >> r) & 1): val ^= gates[i][2]
        for j in range(30):
            if (val >> j) & 1: coeff_H_f8[j] |= (1 << r)

    # Check Stage 1A (8 size-4 rows at k_q=0)!
    S_hu = fix14_f8 + hu_f8
    K_hv136 = orth(S_hu, n_f8)
    E_lo = {lo: [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if ((t >> j) & 1) and ((pv >> (lo - 1)) & 1)) for j in range(30)] for lo in [1, 2, 3]}
    tms = [g[2] for g in gates]
    hv_K136 = [sum((((hv_f8[i] & e).bit_count() & 1) << i) for i in range(95)) for e in K_hv136]
    cH_K136 = [sum((((coeff_H_f8[j] & e).bit_count() & 1) << j) for j in range(30)) for e in K_hv136]
    x_s4 = {}; s4_ok = True
    for r in range(n_f8, n_f8 + n_s4):
        d = rows[r]; a0 = d[0]
        A = list(fix14_f8); b = [((v >> a0) & 1) for v in fix14_1219]
        for lo in [1, 2, 3]:
            for j in range(30):
                A.append(E_lo[lo][j])
                b.append(((data30[j] >> d[lo]) & 1) ^ ((data30[j] >> a0) & 1) ^ ((coeff_L >> (7*j + lo - 1)) & 1))
        x0, nulls = solve_gf2(A, b, n_f8)
        if x0 is None: s4_ok = False; break
        Bk = bs(K_hv136); U_free = []
        for nv in nulls:
            if red(Bk, nv)[0] != 0: add(Bk, nv); U_free.append(nv)
        tgt0 = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
        res = call_solve_s2(U_free, hv_K136, cH_K136, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1<<18, seed=1000+r)
        if res is None: s4_ok = False; break
        m, cm = res; xs = x0
        for bi in ids(m): xs ^= U_free[bi]
        for ei in ids(cm): xs ^= K_hv136[ei]
        x_s4[r] = xs
    if not s4_ok: continue
    first_gates = list(range(63, 95))
    rk_f = rank(fix14_f8 + [v for i in first_gates for v in (hu_f8[i], hv_f8[i])])
    if rk_f > 76: continue
    print(f"seed={seed_try}: Dual-Flag (2,0) Stage0+1A PASS! rk(fix14+first_32)={rk_f} (d_ov={78-rk_f} -> k0={14+90-rk_f}!), nK={len(K_hv136)} ({time.time()-t0:.2f}s)", flush=True)
    stage0_ok = True
    break
assert stage0_ok, "Dual-Flag Stage 0 + 1A failed!"

def ext144(v_f8):
    v = v_f8
    for r in range(n_f8, n_f8 + n_s4):
        if (v_f8 & x_s4[r]).bit_count() & 1: v |= (1 << r)
    return v

H_144 = [ext144(1 << i) for i in range(n_f8)]
hu_144 = [ext144(hu_f8[i]) for i in range(95)]
hv_144 = [ext144(hv_f8[i]) for i in range(95)]
E1_144 = [ext144(E_lo[1][j]) for j in range(30)]

min_m0 = 32
rem_gates = list(range(63))
ord_full = first_gates + rem_gates

# Verify EXACT worst-case streaming peak <= 99 (128Q) in G_145!
fix17_g = list(fix14_f8) + [1 << 138, (1 << 139) | (1 << 136), (1 << 140) | (1 << 137)]
L7_g = [1 << (138 + b) for b in range(7)]
um_g = [hu_f8[i] | (pt2L7(gates[i][0]) << 138) for i in range(95)]
vm_g = [hv_f8[i] | (pt2L7(gates[i][1]) << 138) for i in range(95)]
BG = {}
for v in fix17_g + um_g + vm_g + L7_g:
    if red(BG, v)[0]: add(BG, v, 1 << len(BG))
dimG = len(BG); assert dimG == 145
fix17_c = [red(BG, v)[1] for v in fix17_g]
um_c = [red(BG, v)[1] for v in um_g]; vm_c = [red(BG, v)[1] for v in vm_g]
BR = bs(fix17_c); right = [0]*96; right[95] = len(BR)
for k in range(94, -1, -1):
    g = ord_full[k]; add(BR, um_c[g]); add(BR, vm_c[g]); right[k] = len(BR)
pk_wc = max([99] + [min(dimG, 99 + 2*(k + 1 - min_m0)) + right[k] - dimG for k in range(min_m0, 95)])
print(f"Dual-Flag ord_full verified! dimG={dimG}, EXACT worst-case peak={pk_wc} (<=99 = 128Q GUARANTEED!!), right[32..36]={right[32:37]}", flush=True)
assert pk_wc <= 99, f"pk_wc={pk_wc} > 99!"

# STAGE 1B: Grow U_14 -> U_26 in S_hu_cur, then roll U_26 -> U_28 (+ T90 -> U_29!) with fast 30s re-roll so d=28 NEVER stalls!
U_base = list(fix14_144); G_base = []
P_H144 = orth(H_144, 144)
while len(U_base) < 19:
    Q_c = orth(U_base + E1_144, 144)[:60]
    res = call_target_step(U_base, P_H144, Q_c, 144, max_trials=500000, seed=100 + len(U_base))
    assert res is not None
    a, b = res; p = apply(U_base, a) & apply(U_base, b)
    U_base.append(p); G_base.append((a, b, p))

S_hu_cur = U_base + hu_144
P_Shu = orth(S_hu_cur, 144)
while len(U_base) < 26:
    Q_c = orth(U_base + E1_144, 144)[:60]
    res = None
    for r_try in range(4):
        res = call_target_step(U_base, P_Shu, Q_c, 144, max_trials=10000000, seed=200 + len(U_base) + 1000*r_try)
        if res is not None: break
    assert res is not None
    a, b = res; p = apply(U_base, a) & apply(U_base, b)
    U_base.append(p); G_base.append((a, b, p))

first_vecs = [v for i in first_gates for v in (hu_144[i], hv_144[i])]
k0 = 14 + 90 - rk_f
assert k0 >= 28
U144 = None; U144_gates = None; P_T90 = None
# Grow U_{k0} -> U_{33} with fast short-cap backtracking so an empty-room U_d NEVER stalls!
step_caps = {28: 250000000, 29: 200000000, 30: 160000000, 31: 120000000, 32: 80000000}
for roll in range(25):
    Uc = list(U_base); Gc = list(G_base)
    while len(Uc) < k0:
        Q_c = orth(Uc + E1_144, 144)[:60]
        res = call_target_step(Uc, P_Shu, Q_c, 144, max_trials=10000000, seed=250 + 100*roll + len(Uc))
        assert res is not None
        a, b = res; p = apply(Uc, a) & apply(Uc, b)
        Uc.append(p); Gc.append((a, b, p))
    BT = bs(Uc + first_vecs)
    assert len(BT) <= 90, f"rk(T)={len(BT)} > 90!"
    T90_basis = [v[0] for v in BT.values()]
    P_T = orth(T90_basis, 144)
    # Try climbing k0 -> 33 with local 1-step backtrack if d=30 or d=31 hits an empty room!
    ok_33 = True
    seed_ctr = 3000 + 1000 * roll
    backtracks = 0
    while len(Uc) < 33:
        d_cur = len(Uc)
        Q_c = orth(Uc + E1_144, 144)[:60]
        cap = step_caps.get(d_cur, 60000000)
        t_s = time.time()
        hit = call_target_step(Uc, P_T, Q_c, 144, max_trials=cap, seed=seed_ctr)
        seed_ctr += 17
        if hit is not None:
            a, b = hit; p = apply(Uc, a) & apply(Uc, b)
            Uc.append(p); Gc.append((a, b, p))
            print(f"  Roll {roll}: T_{len(BT)} d={d_cur}->{d_cur+1} hit in {time.time()-t_s:.2f}s!", flush=True)
        else:
            print(f"  Roll {roll}: T_{len(BT)} d={d_cur} missed ({cap//1000000}M in {time.time()-t_s:.1f}s)", flush=True)
            if d_cur > k0 and backtracks < 3:
                Uc.pop(); Gc.pop(); backtracks += 1
                print(f"    -> backtracked to d={len(Uc)} (retry #{backtracks})", flush=True)
            else:
                ok_33 = False; break
    if ok_33:
        U144, U144_gates, P_T90 = Uc, Gc, P_T
        print(f"Roll {roll} REACHED d=33 in T_{len(BT)} (t={time.time()-t0:.2f}s)!!", flush=True)
        break
assert U144 is not None, "Failed reaching d=33 in T90 across 25 rolls!"

# Grow U_{33} -> U_{40} inside T90 (super-critical: E[#sols] >= 80 -> ~1s/step!)
d_mid = 40
while len(U144) < d_mid:
    Q_c = orth(U144 + E1_144, 144)[:60]
    gap = len(P_T90) - (len(U144) - 2)
    trials = max(20000000, 1 << min(28, max(20, gap + 3)))
    t_s = time.time()
    res = None
    for r_try in range(4):
        res = call_target_step(U144, P_T90, Q_c, 144, max_trials=trials, seed=300 + len(U144) + 1000*r_try)
        if res is not None: break
    assert res is not None, f"Failed T90 at d={len(U144)}, gap={gap}"
    a, b = res; p = apply(U144, a) & apply(U144, b)
    U144.append(p); U144_gates.append((a, b, p))
    if len(U144) in (34, 35, d_mid):
        print(f"  T90 step -> d={len(U144)} (gap={gap}, {time.time()-t_s:.2f}s)", flush=True)

nK_now = n_f8 - rank([v & ((1<<n_f8)-1) for v in U144] + hu_f8)
S_hu_lock = U144 + hu_144
P_Shu_lock = orth(S_hu_lock, 144)
T90_lock = orth(P_T90 + P_Shu_lock, 144)
P_T90_lock = orth(T90_lock, 144)
print(f"Grew U_{k0} -> U_{d_mid} in T90! nK_left={nK_now}, dim(T90 cap S_hu_lock)={len(T90_lock)} (codim={len(P_T90_lock)}, eff_gap={len(P_T90_lock)-(d_mid-2)})", flush=True)

# Grow U_40 -> U_71 inside T90_lock (keeping indep of E1) for 3-Link Pre-Stage2 Grassmann Tail-Domino Chain!
D_TRY = 71
while len(U144) < D_TRY:
    Q_c = orth(U144 + E1_144, 144)[:60]
    gap = len(P_T90_lock) - (len(U144) - 2)
    trials = max(20000000, 1 << min(29, max(20, gap + 2)))
    t_s = time.time()
    hit = None
    for r_try in range(6):
        hit = call_target_step(U144, P_T90_lock, Q_c, 144, max_trials=trials, seed=500 + len(U144) + 1000*r_try)
        if hit is not None: break
    assert hit is not None, f"Failed T90_lock at d={len(U144)}, gap={gap}"
    a, b = hit; p = apply(U144, a) & apply(U144, b)
    U144.append(p); U144_gates.append((a, b, p))
    if len(U144) in (41, 42, 43, 50, 60, D_TRY):
        print(f"  T90_lock -> d={len(U144)} (gap={gap}, {time.time()-t_s:.2f}s)", flush=True)

# STAGE 2 WITH 3-LINK PRE-STAGE2 GRASSMANN TAIL-DOMINO CHAIN (n_prot = 0, EXACT PEAK = 99 = 128Q, preparekill GUARANTEED!!):
t2 = time.time()
M136 = (1 << n_f8) - 1; M144 = (1 << (n_f8 + n_s4)) - 1
U_use = list(fix14_195)
for a, b, _ in U144_gates: U_use.append(apply(U_use, a) & apply(U_use, b))
U_f8_loc = [v & M136 for v in U_use]
assert rank(U_f8_loc + E_lo[1]) == len(U_use) + 30
p1_195 = to_rows(p1_1219, nr); p2_195 = to_rows(p2_1219, nr); p3_195 = to_rows(p3_1219, nr)

cols_rem = list(fix17_g)
for g in rem_gates:
    cols_rem.append(hu_f8[g] | (pt2L7(gates[g][0]) << 138))
    cols_rem.append(hv_f8[g] | (pt2L7(gates[g][1]) << 138))
M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))
B_H144_z = {}
for v in H_144: add(B_H144_z, v, 0)

def find_chain_link(cur_144, cur_195, tail_set, n_iters=220):
    prods_144 = []; prods_195 = []; Bp = bs(cur_144)
    for i in range(len(cur_144)):
        for j in range(i):
            v144 = cur_144[i] & cur_144[j]
            if red(Bp, v144)[0]: add(Bp, v144); prods_144.append(v144); prods_195.append(cur_195[i] & cur_195[j])
    B_t = dict(B_H144_z); Q_f8 = []; Q_195 = []
    B_ex = bs(U_f8_loc + [v & M136 for v in cur_144])
    for idx, v in enumerate(prods_144):
        r, cm = red(B_t, v, 1 << idx, add=True)
        if r == 0:
            vf = apply(prods_144, cm) & M136
            if red(B_ex, vf)[0]: add(B_ex, vf); Q_f8.append(vf); Q_195.append(apply(prods_195, cm))
    B_both = {}; deps = []
    for idx, v in enumerate(cols_rem):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vf in enumerate(Q_f8):
        r, cm = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
        if r == 0: deps.append(cm)
    outside_idx = [i for i, g in enumerate(rem_gates) if g not in tail_set]
    inside_idx = [i for i, g in enumerate(rem_gates) if g in tail_set]
    out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
    def out_gw(cm):
        m = (cm & out_mask) >> 17
        return ((m | (m >> 1)) & M_EV).bit_count()
    best_add = 99; best_cands = {}
    for it in range(n_iters):
        p1 = list(outside_idx); rng.shuffle(p1); p2 = list(inside_idx); rng.shuffle(p2)
        arr = deps[:]; piv = 0
        for gi in p1 + p2:
            for side in (0, 1):
                if piv == len(arr): break
                bit = 1 << (17 + 2 * gi + side)
                fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                if fnd != -1:
                    arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                    for r in range(len(arr)):
                        if r != piv and (arr[r] & bit): arr[r] ^= pv
                    piv += 1
        for i in range(len(arr)):
            vi = arr[i]
            if (vi >> len(cols_rem)) != 0:
                aw = out_gw(vi)
                if aw <= best_add + 2: best_cands[vi >> len(cols_rem)] = (aw, vi)
                if aw < best_add: best_add = aw
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_rem)) == 0: continue
                aw = out_gw(vij)
                if aw <= best_add + 2: best_cands[vij >> len(cols_rem)] = (aw, vij)
                if aw < best_add: best_add = aw
    out = []
    for aw, cm in sorted(best_cands.values(), key=lambda x: x[0])[:8]:
        qm = cm >> len(cols_rem)
        vf = apply(Q_f8, qm); v195 = apply(Q_195, qm)
        gs = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
        out.append((aw, vf, v195 & M144, v195, gs))
    return out

c0 = find_chain_link(list(fix14_144), list(fix14_195), set(), 300)
best_triples = []
for aw0, v0f, v0_144, v0_195, gs0 in c0[:5]:
    c1 = find_chain_link(list(fix14_144) + [v0_144], list(fix14_195) + [v0_195], gs0, 220)
    for aw1, v1f, v1_144, v1_195, gs1 in c1[:4]:
        t01 = gs0 | gs1
        if len(t01) > 33: continue
        c2 = find_chain_link(list(fix14_144) + [v0_144, v1_144], list(fix14_195) + [v0_195, v1_195], t01, 200)
        for aw2, v2f, v2_144, v2_195, gs2 in c2[:4]:
            t012 = t01 | gs2
            if len(t012) <= 34:
                best_triples.append((len(t012), v0f, v0_195, v1f, v1_195, v2f, v2_195, t012))
best_triples.sort(key=lambda x: x[0])
print(f"3-LINK Pre-Stage2 top |t012| = {[x[0] for x in best_triples[:15]]} (total<=34: {len(best_triples)}, t={time.time()-t2:.2f}s)!!", flush=True)
assert best_triples, "No 3-link triple with |t012| <= 34!"

def lift1219(v195):
    out = 0
    for r in range(nr):
        if (v195 >> r) & 1:
            for a in rows[r].values(): out |= (1 << a)
    return out

p2_12, p3_12 = lift1219(p2_195), lift1219(p3_195)
x_12, y_12, z_12 = addresses[4], addresses[5] ^ p2_12, addresses[6] ^ p3_12
L7_12 = [x_12, y_12, z_12, x_12 & y_12, x_12 & z_12, y_12 & z_12, x_12 & y_12 & z_12]
fix17_12 = [lift1219(v) for v in fix14_195] + [addresses[4], addresses[5], addresses[6]]
final_out = [a | (b << N1219) for i, (a, b) in enumerate(zip(word(BANK), word(BANK - 1))) if i % 7 < 6]

solved_domino = None
for idx2, (lt012, v0f, v0_195, v1f, v1_195, v2f, v2_195, t012) in enumerate(best_triples[:40]):
    K_hv_s2 = orth(U_f8_loc + hu_f8 + [v0f, v1f, v2f], n_f8)
    hv_K_s2 = [sum((((hv_f8[i] & e).bit_count() & 1) << i) for i in range(95)) for e in K_hv_s2]
    cH_K_s2 = [sum((((coeff_H_f8[j] & e).bit_count() & 1) << j) for j in range(30)) for e in K_hv_s2]
    xp = dict(x_s4); ok = True
    for r in range(n_f8 + n_s4, nr):
        d = rows[r]; a0 = d[0]
        A = list(U_f8_loc) + [v0f, v1f, v2f]
        b = [((v >> r) & 1) for v in U_use] + [(v0_195 >> r) & 1, (v1_195 >> r) & 1, (v2_195 >> r) & 1]
        if len(d) == 2:
            for j in range(30):
                A.append(E_lo[1][j])
                b.append(((data30[j] >> d[1]) & 1) ^ ((data30[j] >> a0) & 1) ^ ((coeff_L >> (7 * j)) & 1))
        x0, nulls = solve_gf2(A, b, n_f8)
        if x0 is None: ok = False; break
        Bk = bs(K_hv_s2); U_free = []
        for nv in nulls:
            if red(Bk, nv)[0] != 0: add(Bk, nv); U_free.append(nv)
        tgt0 = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
        res = call_solve_s2(U_free, hv_K_s2, cH_K_s2, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1 << 25, seed=9000 + 100 * idx2 + r)
        if res is None:
            print(f"  cand {idx2} (|t012|={lt012}, nU={len(U_free)}, nK={len(K_hv_s2)}) missed row {r}", flush=True)
            ok = False; break
        m, cm = res; xs = x0
        for bi in ids(m): xs ^= U_free[bi]
        for ei in ids(cm): xs ^= K_hv_s2[ei]
        xp[r] = xs
    if not ok: continue
    print(f"STAGE 2 PASSED (cand {idx2}, |t012|={lt012}, nK={len(K_hv_s2)}) in {time.time()-t2:.2f}s!! Testing Step 3 + preparekill...", flush=True)

    def ext195_loc(v_f8):
        v = v_f8
        for rp in range(n_f8, nr):
            if (v_f8 & xp[rp]).bit_count() & 1: v |= (1 << rp)
        return v
    H_195_c = [ext195_loc(1 << rf) for rf in range(n_f8)] + [p1_195, p2_195, p3_195]
    hu_195_c = [ext195_loc(hu_f8[i]) for i in range(95)]; hv_195_c = [ext195_loc(hv_f8[i]) for i in range(95)]
    coeff_H_195_c = [ext195_loc(coeff_H_f8[j]) for j in range(30)]
    um_c12 = []; vm_c12 = []
    for i, (pu, pv, tm) in enumerate(gates):
        u = lift1219(hu_195_c[i]); mu = pt2L7(pu)
        for b in range(7):
            if (mu >> b) & 1: u ^= L7_12[b]
        v = lift1219(hv_195_c[i]); mv = pt2L7(pv)
        for b in range(7):
            if (mv >> b) & 1: v ^= L7_12[b]
        um_c12.append(u); vm_c12.append(v)
    H_nop1_c = [v for v in H_195_c if v != p1_195]
    BG_c = {}
    for v in fix17_12 + [lift1219(vh) for vh in H_nop1_c] + L7_12:
        if red(BG_c, v)[0]: add(BG_c, v, 1 << len(BG_c))
    to_gc = lambda v: red(BG_c, v)[1]
    fix17_gc = [to_gc(v) for v in fix17_12]
    um_gc = [to_gc(v) for v in um_c12]; vm_gc = [to_gc(v) for v in vm_c12]
    cols_gc = list(fix17_gc) + [v for g in rem_gates for v in (um_gc[g], vm_gc[g])]
    BH_c = {}
    for v in H_nop1_c: add(BH_c, v, 0)

    cur_base = list(fix14_195) + [v0_195, v1_195, v2_195]
    prods = []; Bp = bs(cur_base)
    for i in range(len(cur_base)):
        for j in range(i):
            vp = cur_base[i] & cur_base[j]
            if red(Bp, vp)[0]: add(Bp, vp); prods.append(vp)
    B_t = dict(BH_c); H3_195 = []; B_cur = bs(cur_base)
    for idx, vp in enumerate(prods):
        r, cm = red(B_t, vp, 1 << idx, add=True)
        if r == 0:
            vh = apply(prods, cm)
            if red(B_cur, vh)[0]: add(B_cur, vh); H3_195.append(vh)
    H3_g = [to_gc(lift1219(vh)) for vh in H3_195]
    B_both = {}; deps_3 = []
    for idx, v in enumerate(cols_gc):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps_3.append(cm)
    for qi, vg in enumerate(H3_g):
        r, cm = red(B_both, vg, 1 << (len(cols_gc) + qi), add=True)
        if r == 0: deps_3.append(cm)
    outside_idx = [i for i, g in enumerate(rem_gates) if g not in t012]
    inside_idx = [i for i, g in enumerate(rem_gates) if g in t012]
    out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
    def out_gw3(cm):
        m = (cm & out_mask) >> 17
        return ((m | (m >> 1)) & M_EV).bit_count()
    max_add3 = 41 - len(t012)
    step3_cands = {}
    for it in range(800):
        p1 = list(outside_idx); rng.shuffle(p1); p2 = list(inside_idx); rng.shuffle(p2)
        arr = deps_3[:]; piv = 0
        for gi in p1 + p2:
            for side in (0, 1):
                if piv == len(arr): break
                bit = 1 << (17 + 2 * gi + side)
                fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                if fnd != -1:
                    arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                    for r in range(len(arr)):
                        if r != piv and (arr[r] & bit): arr[r] ^= pv
                    piv += 1
        for i in range(len(arr)):
            vi = arr[i]
            if (vi >> len(cols_gc)) != 0 and out_gw3(vi) <= max_add3:
                step3_cands[vi >> len(cols_gc)] = vi
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_gc)) != 0 and out_gw3(vij) <= max_add3:
                    step3_cands[vij >> len(cols_gc)] = vij
    print(f"  cand {idx2}: found {len(step3_cands)} Step 3 vectors with |ts| <= 41!", flush=True)
    ts_try_list = []
    for cm3 in list(step3_cands.values())[:30]:
        new_gs3 = {rem_gates[b >> 1] for b in ids((cm3 >> 17) & ((1 << (2 * len(rem_gates))) - 1))} - t012
        ts_try_list.append(t012 | new_gs3)
    ts_try_list.append(set(t012))  # Also test greedy 99-wire pad of t012 directly!
    for s3_idx, ts_try in enumerate(ts_try_list):
        base_L = list(fix17_12); B_base = span(base_L)[0]
        for g in sorted(ts_try):
            for v in (um_c12[g], vm_c12[g]):
                if red_r(B_base, v)[0]: base_L.append(v); B_base = span(base_L)[0]
        if len(base_L) > 99: continue
        rem_pool = [g for g in rem_gates if g not in ts_try]
        for pad_try in range(4):
            t_pad = sorted(ts_try)
            L_fin = list(base_L); BLf = dict(B_base)
            pool = list(rem_pool)
            if pad_try > 0: rng.shuffle(pool)
            for g in pool:
                add_v = [v for v in (um_c12[g], vm_c12[g]) if red_r(BLf, v)[0]]
                if len(add_v) == 2 and add_v[0] == add_v[1]: add_v = add_v[:1]
                if len(L_fin) + len(add_v) <= 99:
                    t_pad.append(g)
                    for v in add_v:
                        if red_r(BLf, v)[0]: L_fin.append(v); BLf = span(L_fin)[0]
            V_f = [v | (v << N1219) for v in L_fin]
            R_f = V_f[:17] + final_out + V_f[17:]
            try:
                Y, sol = preparekill(R_f, 47)
                rem_new = [g for g in rem_gates if g not in t_pad] + t_pad
                ord_new = list(first_gates) + rem_new
                print(f"=== HIT! cand {idx2} s3_idx={s3_idx} pad={pad_try}: len(L_fin)={len(L_fin)} ({len(L_fin)+29}Q <= 128Q), |t_pad|={len(t_pad)}, preparekill PASSED ({len(sol)} killed)!! ===", flush=True)
                solved_domino = (xp, H_195_c, hu_195_c, hv_195_c, coeff_H_195_c, ord_new, len(t_pad))
                break
            except AssertionError:
                pass
        if solved_domino is not None: break
    if solved_domino is not None: break

assert solved_domino is not None, "Stage 2 + 3-Link Domino failed across 40 candidates!"
x_part, H_195, hu_195, hv_195, coeff_H_195, ord_full, n_tail_keep = solved_domino
U_195 = U_use
dimH = rank(H_195)
assert dimH == 139

for r in range(nr):
    for lo, a in rows[r].items():
        got = sum((((coeff_H_195[j] >> r) & 1) << j) for j in range(30))
        if lo > 0:
            for j in range(30):
                if (coeff_L >> (7 * j + lo - 1)) & 1: got ^= (1 << j)
        for i, (pu, pv, t) in enumerate(gates):
            u = ((hu_195[i] >> r) & 1) ^ (0 if lo == 0 else ((pu >> (lo - 1)) & 1))
            v = ((hv_195[i] >> r) & 1) ^ (0 if lo == 0 else ((pv >> (lo - 1)) & 1))
            if u & v: got ^= t
        want = sum((((data30[j] >> a) & 1) << j) for j in range(30))
        assert got == want
print("100% VERIFIED ON ALL 1,219 ADDRESSES x 30 DATA BITS!!", flush=True)

U_tot = U_195 + [p1_195, p2_195, p3_195]
first_195 = [v for i in first_gates for v in (hu_195[i], hv_195[i])]
print(f"rk(U_tot)={rank(U_tot)}, rk(T93 = U_tot + first_{min_m0})={rank(U_tot + first_195)} (<=93 with p1 -> 92 after retiring p1 -> 128Q!!)", flush=True)

out_pkl = SCR / f"bank{BANK}_224_g145.pkl"
pickle.dump(dict(
    bank=BANK, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH,
    gates=gates, coeff_L=coeff_L, hu_199=hu_195, hv_199=hv_195, coeff_H_199=coeff_H_195,
    H_199=H_195, U81_199=U_195, U144_gates=U144_gates,
    p1_199=p1_195, p2_199=p2_195, p3_199=p3_195,
    fix14_199=fix14_195, first_gates=first_gates, ord_full=ord_full, min_m0=min_m0, p1_mask=p1_mask,
    n_tail_keep=n_tail_keep,
), open(out_pkl, "wb"))
print(f"SAVED 100% 128Q-GUARANTEED {out_pkl} in {time.time()-t0:.2f}s!!", flush=True)
