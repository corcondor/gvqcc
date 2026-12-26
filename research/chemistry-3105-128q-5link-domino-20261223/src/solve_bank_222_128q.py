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
fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
p1_fix14_mask = 6145  # 1 ^ tag_2 ^ tag_3 -> f8=134, s4=6, f8+s4=140, nr=203, dimH=137 -> 222 PAID @ 128Q!!
p1_mask = p1_fix14_mask
lin_p1 = 0
for i in range(len(fix14_1219)):
    if (p1_fix14_mask >> i) & 1: lin_p1 ^= fix14_1219[i]
p1_1219 = a_bits[10] & lin_p1
p2_1219 = p1_1219 & a_bits[5]
p3_1219 = p1_1219 & a_bits[6]

rm = {}
for a in range(N):
    hi = a & ~((1 << 4) | (1 << 5) | (1 << 6))
    v1 = (p1_1219 >> a) & 1; v2 = (p2_1219 >> a) & 1; v3 = (p3_1219 >> a) & 1
    lo = ((a >> 4) & 1) | ((((a >> 5) & 1) ^ v2) << 1) | ((((a >> 6) & 1) ^ v3) << 2)
    rm.setdefault((hi, v1, v2, v3), {})[lo] = a

rows = [d for _, d in sorted(rm.items(), key=lambda it: ({8: 0, 4: 1, 2: 2, 1: 3}[len(it[1])], it[0]))]
nr = len(rows); n_f8, n_s4, n_s2, n_s1 = 134, 6, 60, 3
n_140 = n_f8 + n_s4
assert (sum(len(d)==8 for d in rows), sum(len(d)==4 for d in rows), sum(len(d)==2 for d in rows), sum(len(d)==1 for d in rows)) == (n_f8, n_s4, n_s2, n_s1)
print(f"=== BANK {BANK} (1-gate 6145 + Dual-Flag (2,0) + Birthday-Absorbed 3-Link Domino -> 222 PAID @ 128Q!!) ===", flush=True)

M_f8 = []
for r in range(n_f8):
    d = rows[r]; row210 = 0
    for j in range(30):
        v0 = (data30[j] >> d[0]) & 1
        for lo in range(1, 8):
            if (((data30[j] >> d[lo]) & 1) ^ v0): row210 |= (1 << (7*j + (lo - 1)))
    M_f8.append(row210)
V_perp = orth([r ^ M_f8[0] for r in M_f8[1:]], 210)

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
            if (r >> (c2 - 1)) & 1: r2, y2 = rref[c2]; r ^= r2; y ^= y2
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
fix14_f8 = [to_rows(v, n_f8) for v in fix14_1219]
fix14_140 = [to_rows(v, n_140) for v in fix14_1219]
fix14_199 = [to_rows(v, nr) for v in fix14_1219]

def eval_vec(xv, hu_f8, hv_f8, coeff_H_f8):
    hu = sum((((hu_f8[i] & xv).bit_count() & 1) << i) for i in range(95))
    hv = sum((((hv_f8[i] & xv).bit_count() & 1) << i) for i in range(95))
    cH = sum((((coeff_H_f8[j] & xv).bit_count() & 1) << j) for j in range(30))
    return hu, hv, cH

def call_solve_s2(U_free, hv_K_list, cH_K_list, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1<<24, seed=1):
    hu0, hv0, cH0 = eval_vec(x0, hu_f8, hv_f8, coeff_H_f8)
    U_eval = [eval_vec(u, hu_f8, hv_f8, coeff_H_f8) for u in U_free]
    M64 = (1 << 64) - 1
    lines = [f"{len(U_free)} {len(hv_K_list)} {max_trials} {seed:x}"]
    lines.append(f"{tgt0:x} {hu0 & M64:x} {hu0 >> 64:x} {hv0 & M64:x} {hv0 >> 64:x} {cH0:x}")
    lines.append(" ".join(f"{t:x}" for t in tms))
    for hu, hv, cH in U_eval: lines.append(f"{hu & M64:x} {hu >> 64:x} {hv & M64:x} {hv >> 64:x} {cH:x}")
    for hv, cH in zip(hv_K_list, cH_K_list): lines.append(f"{hv & M64:x} {hv >> 64:x} {cH:x}")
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

def solve_s4_exact(U_free, hv_K, cH_K, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms):
    hu0, hv0, cH0 = eval_vec(x0, hu_f8, hv_f8, coeff_H_f8)
    U_ev = [eval_vec(u, hu_f8, hv_f8, coeff_H_f8) for u in U_free]
    nU = len(U_free); nK = len(hv_K)
    for m in range(1 << nU):
        hu = hu0; hv = hv0; cH = cH0
        for b in ids(m):
            hu ^= U_ev[b][0]; hv ^= U_ev[b][1]; cH ^= U_ev[b][2]
        rhs = tgt0 ^ cH
        for i in ids(hu & hv): rhs ^= tms[i]
        B_lin = {}
        for e in range(nK):
            col = cH_K[e]
            for i in ids(hu & hv_K[e]): col ^= tms[i]
            add(B_lin, col, 1 << e)
        rem, cm = red(B_lin, rhs)
        if rem == 0: return m, cm
    return None

def build_rref(base):
    B = bs(base); rref = {}
    for p in sorted(B.keys()):
        v = B[p][0]
        for p2 in list(rref.keys()):
            if (v >> p2) & 1: v ^= rref[p2]
        rref[p] = v
    rl = sorted(rref.items(), reverse=True)
    def canon(v):
        for p, pv in rl:
            if (v >> p) & 1: v ^= pv
        return v
    return canon

# STAGE 0 + 1A: Dual-Flag (2, 0), nA = 62 (first_33)!
N_A = 62
MIN_M0 = 95 - N_A  # 33
M134 = (1 << n_f8) - 1
stage0_ok = False
for seed_try in range(SEED_START, SEED_START + 400):
    rng = random.Random(seed_try)
    PA = [apply(Z_67, rng.randrange(1, 1 << len(Z_67))) for _ in range(12)]
    PB = [apply(Z_45, rng.randrange(1, 1 << len(Z_45))) for _ in range(10)]
    P_base = PA[:10] + PB[:10]; P_big = PA + PB
    if rank(P_big) != 22: continue
    cands_A_lo = gen_cands_stage0(P_big, rng, only_lo123=True)
    cands_A_all = gen_cands_stage0(P_big, rng, only_lo123=False)
    cands_B_all = gen_cands_stage0(P_base, rng, only_lo123=False)
    for shuf in range(20):
        rng.shuffle(cands_A_lo)
        cands_A_lo.sort(key=lambda c: 0 if not (c[0] & c[1]) else 1)
        B_W = {}; gates_A = []
        for pu, pv, t, w1, w2 in cands_A_lo:
            if red(B_W, w1)[0] == 0: continue
            B_tmp = dict(B_W); add(B_tmp, w1)
            if red(B_tmp, w2)[0] != 0:
                add(B_W, w1, 1 << (2*len(gates_A))); add(B_W, w2, 1 << (2*len(gates_A) + 1))
                gates_A.append((pu, pv, t))
                if len(gates_A) == N_A: break
        if len(gates_A) < N_A:
            rng.shuffle(cands_A_all)
            cands_A_all.sort(key=lambda c: (0 if (c[1] & 7) and not (c[0] & c[1]) else (1 if (c[1] & 7) else 2)))
            n_non = 0
            for pu, pv, t, w1, w2 in cands_A_all:
                if not (pv & 7) and n_non >= 8: continue
                if red(B_W, w1)[0] == 0: continue
                B_tmp = dict(B_W); add(B_tmp, w1)
                if red(B_tmp, w2)[0] != 0:
                    add(B_W, w1, 1 << (2*len(gates_A))); add(B_W, w2, 1 << (2*len(gates_A) + 1))
                    gates_A.append((pu, pv, t))
                    if not (pv & 7): n_non += 1
                    if len(gates_A) == N_A: break
        if len(gates_A) != N_A: continue
        rng.shuffle(cands_B_all)
        cands_B_all.sort(key=lambda c: (0 if (c[1] & 7) and not (c[0] & c[1]) else (1 if (c[1] & 7) else 2)))
        gates_B = []
        for pu, pv, t, w1, w2 in cands_B_all:
            if red(B_W, w1)[0] == 0: continue
            B_tmp = dict(B_W); add(B_tmp, w1)
            if red(B_tmp, w2)[0] != 0:
                idx = N_A + len(gates_B)
                add(B_W, w1, 1 << (2*idx)); add(B_W, w2, 1 << (2*idx + 1))
                gates_B.append((pu, pv, t))
                if len(gates_B) == MIN_M0: break
        if len(gates_B) != MIN_M0: continue
        gates = gates_A + gates_B

        C_lo = 0
        for pu, pv, t in gates:
            if pu & pv: C_lo ^= sum(((pu & pv) << (7*j)) for j in ids(t))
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

        first_gates = list(range(N_A, 95))
        rk_f = rank(fix14_f8 + [v for i in first_gates for v in (hu_f8[i], hv_f8[i])])
        if rk_f > 78: continue

        fix17_g = list(fix14_f8) + [1 << 136, (1 << 137) | (1 << 134), (1 << 138) | (1 << 135)]
        L7_g = [1 << (136 + b) for b in range(7)]
        um_g = [hu_f8[i] | (pt2L7(gates[i][0]) << 136) for i in range(95)]
        vm_g = [hv_f8[i] | (pt2L7(gates[i][1]) << 136) for i in range(95)]
        BG = {}
        for v in fix17_g + um_g + vm_g + L7_g:
            if red(BG, v)[0]: add(BG, v, 1 << len(BG))
        dimG = len(BG)
        if dimG != 143: continue
        fix17_c = [red(BG, v)[1] for v in fix17_g]
        um_c = [red(BG, v)[1] for v in um_g]; vm_c = [red(BG, v)[1] for v in vm_g]
        rem_gates = list(range(N_A))
        ord_full_try = first_gates + rem_gates
        BR = bs(fix17_c); right = [0]*96; right[95] = len(BR)
        for k in range(94, -1, -1):
            g = ord_full_try[k]; add(BR, um_c[g]); add(BR, vm_c[g]); right[k] = len(BR)
        pk_wc = max([99] + [min(dimG, 99 + 2*(k + 1 - MIN_M0)) + right[k] - dimG for k in range(MIN_M0, 95)])
        if pk_wc > 99 or right[MIN_M0] > 140: continue

        S_hu = fix14_f8 + hu_f8
        K_hv134 = orth(S_hu, n_f8)
        E_lo = {lo: [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if ((t >> j) & 1) and ((pv >> (lo - 1)) & 1)) for j in range(30)] for lo in [1, 2, 3]}
        tms = [g[2] for g in gates]
        hv_K = [sum((((hv_f8[i] & e).bit_count() & 1) << i) for i in range(95)) for e in K_hv134]
        cH_K = [sum((((coeff_H_f8[j] & e).bit_count() & 1) << j) for j in range(30)) for e in K_hv134]
        x_s4 = {}; s4_ok = True
        for r in range(n_f8, n_f8 + n_s4):
            d = rows[r]; a0 = d[0]
            A = list(fix14_f8); b = [((v >> a0) & 1) for v in fix14_1219]
            for lo in [1, 2, 3]:
                for j in range(30):
                    A.append(E_lo[lo][j])
                    b.append(((data30[j] >> d[lo]) & 1) ^ ((data30[j] >> a0) & 1) ^ ((coeff_L >> (7 * j + lo - 1)) & 1))
            x0, nulls = solve_gf2(A, b, n_f8)
            if x0 is None: s4_ok = False; break
            Bk = bs(K_hv134); U_free = []
            for nv in nulls:
                if red(Bk, nv)[0] != 0: add(Bk, nv); U_free.append(nv)
            tgt0 = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
            if len(U_free) <= 8:
                res = solve_s4_exact(U_free, hv_K, cH_K, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms)
            else:
                res = call_solve_s2(U_free, hv_K, cH_K, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1 << 20, seed=100 * seed_try + r)
            if res is None: s4_ok = False; break
            m, cm = res; xs = x0
            for bi in ids(m): xs ^= U_free[bi]
            for ei in ids(cm): xs ^= K_hv134[ei]
            x_s4[r] = xs
        if not s4_ok: continue
        print(f"seed={seed_try} shuf={shuf}: Bank {BANK} Stage0+1A PASS! rk_f={rk_f}, right[33]={right[33]}/143, PK_WC={pk_wc}, nK={len(K_hv134)} ({time.time()-t0:.2f}s)", flush=True)
        stage0_ok = True
        break
    if stage0_ok: break

assert stage0_ok, f"Bank {BANK} Stage 0+1A failed!"

def ext140(v_f8):
    v = v_f8
    for r in range(n_f8, n_f8 + n_s4):
        if (v_f8 & x_s4[r]).bit_count() & 1: v |= (1 << r)
    return v

H_140 = [ext140(1 << i) for i in range(n_f8)]
hu_140 = [ext140(hu_f8[i]) for i in range(95)]
hv_140 = [ext140(hv_f8[i]) for i in range(95)]
E1_140 = [ext140(E_lo[1][j]) for j in range(30)]
first_vecs_140 = [v for i in first_gates for v in (hu_140[i], hv_140[i])]
P_H140 = orth(H_140, n_140)
assert len(P_H140) == 6
piP = [sum((((p >> b) & 1) << pi) for pi, p in enumerate(P_H140)) for b in range(n_140)]

# ==============================================================================
# STAGE 1A.5: EXHAUSTIVE-TBL0 4-LINK (11-GATE -> U_25!!) DOMINO ABSORPTION!!
# Absorbs ALL 4 Domino links (v0, v1, v2, v3) with |t0123| <= 38 into U_14 -> U_25
# (1 free step -> fresh T_90 every roll! nK=14 -> nK=9 at d=31! d=72 -> GAP3A=27!
#  Full-203 H4_199 has dim=35 -> Link 4 fits in |t01234|<=41, dom_keep=[] -> PEAK=99 = 128Q!!)
# ==============================================================================
t_dom = time.time()
BH140 = {}
for v in H_140: add(BH140, v, 0)
cols_rem = list(fix17_g) + [v for g in rem_gates for v in (um_g[g], vm_g[g])]
M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))

canon0 = build_rref(fix14_140)
M6 = [[apply(piP, fix14_140[i] & fix14_140[j]) for j in range(14)] for i in range(14)]
tbl0 = {}
for am_hi in range(1, 1 << 13):
    am = am_hi << 1
    av = apply(fix14_140, am)
    cols = [0] * 14
    for i in ids(am):
        mi = M6[i]
        for j in range(14): cols[j] ^= mi[j]
    B6 = {}; ker = []
    for j in range(1, 14):
        r, cm = red(B6, cols[j], 1 << j, add=True)
        if r == 0: ker.append(cm)
    if not ker: continue
    nk = len(ker)
    k_vals = [apply(fix14_140, km) for km in ker]
    cur_bm = 0; cur_bv = 0
    for step in range(1, 1 << nk):
        lsb = (step & -step).bit_length() - 1
        cur_bm ^= ker[lsb]; cur_bv ^= k_vals[lsb]
        if cur_bm <= am: continue
        c = canon0(av & cur_bv)
        if c and c not in tbl0: tbl0[c] = (am, cur_bm)
pool0 = list(tbl0.keys())
print(f"EXHAUSTIVE tbl0 size = {len(pool0)} ({time.time()-t_dom:.2f}s)", flush=True)

def solve2_Q0(target_140):
    tc = canon0(target_140)
    if tc == 0: return []
    if tc in tbl0: return [tbl0[tc]]
    for c in pool0:
        if (c ^ tc) in tbl0: return [tbl0[c], tbl0[c ^ tc]]
    return None

def find_links(base_140, cur_gs, n_iters=240, top_k=80, only_last_and_fix14=False):
    prods_140 = []; Bp = bs(base_140)
    if only_last_and_fix14 and len(base_140) > 14:
        for i in range(14):
            for j in range(i):
                vp = base_140[i] & base_140[j]
                if red(Bp, vp)[0]: add(Bp, vp); prods_140.append(vp)
        last_v = base_140[-1]
        for j in range(1, 14):
            vp = last_v & base_140[j]
            if red(Bp, vp)[0]: add(Bp, vp); prods_140.append(vp)
    else:
        for i in range(len(base_140)):
            for j in range(i):
                vp = base_140[i] & base_140[j]
                if red(Bp, vp)[0]: add(Bp, vp); prods_140.append(vp)
    B_t = dict(BH140); Q_140 = []; B_cur = bs(base_140)
    for idx, vp in enumerate(prods_140):
        r, cm = red(B_t, vp, 1 << idx, add=True)
        if r == 0:
            vh = apply(prods_140, cm)
            if red(B_cur, vh)[0]: add(B_cur, vh); Q_140.append(vh)
    Q_f8 = [v & M134 for v in Q_140]
    B_both = {}; deps = []
    for idx, v in enumerate(cols_rem):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vf in enumerate(Q_f8):
        r, cm = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
        if r == 0: deps.append(cm)
    outside_idx = [i for i, g in enumerate(rem_gates) if g not in cur_gs]
    inside_idx = [i for i, g in enumerate(rem_gates) if g in cur_gs]
    out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
    def out_gw(cm):
        m = (cm & out_mask) >> 17
        return ((m | (m >> 1)) & M_EV).bit_count()
    rng2 = random.Random(42 + BANK); best_add = 99; best_cands = {}
    for it in range(n_iters):
        p1 = list(outside_idx); rng2.shuffle(p1); p2 = list(inside_idx); rng2.shuffle(p2)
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
                if aw <= best_add + 4: best_cands[vi >> len(cols_rem)] = (aw, vi)
                if aw < best_add: best_add = aw
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_rem)) == 0: continue
                aw = out_gw(vij)
                if aw <= best_add + 4: best_cands[vij >> len(cols_rem)] = (aw, vij)
                if aw < best_add: best_add = aw
    out = []
    for aw, cm in sorted(best_cands.values(), key=lambda x: x[0])[:top_k]:
        qm = cm >> len(cols_rem)
        v140 = apply(Q_140, qm)
        gs = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
        out.append((aw, v140, gs))
    return out

U_base = list(fix14_140); G_base = []
def add_u_gate(a_mask, b_mask):
    vp = apply(U_base, a_mask) & apply(U_base, b_mask)
    assert apply(piP, vp) == 0
    rem, cm = red(bs(U_base), vp)
    if rem == 0: return cm
    idx = len(U_base)
    U_base.append(vp); G_base.append((a_mask, b_mask, vp))
    return 1 << idx

def express_in(basis_list, vec):
    r, cm = red(bs(basis_list), vec)
    assert r == 0
    return cm

B_Q0full = {}
for v in fix14_140 + [fix14_140[i] & fix14_140[j] for i in range(14) for j in range(i)]:
    add(B_Q0full, v, 0)

def absorb_chain_link(v_prev, target_v):
    B_pv = dict(B_Q0full)
    for i in range(1, 14): add(B_pv, v_prev & fix14_140[i], 1 << i)
    r2, a_mask = red(B_pv, target_v)
    if r2 != 0: return None
    if a_mask == 0:
        dec = solve2_Q0(target_v)
        return ([], dec) if dec is not None else None
    av = apply(fix14_140, a_mask)
    syn = apply(piP, v_prev & av)
    B6 = {}
    for j in range(14): add(B6, apply(piP, fix14_140[j] & av), 1 << j)
    r6, b_mask = red(B6, syn)
    if r6 != 0: return None
    g_pv = (v_prev ^ apply(fix14_140, b_mask)) & av
    rem_q0 = target_v ^ g_pv
    if red(B_Q0full, rem_q0)[0] != 0 or apply(piP, rem_q0) != 0: return None
    dec = solve2_Q0(rem_q0)
    if dec is None: return None
    return ([(b_mask, a_mask, g_pv)], dec)

# Beam search (width 2) over linear combos of v_chain -> 11-gate U_25 with |t0123| <= 37!!
c0 = find_links(fix14_140, set(), 280, 100)
v0_cands = []
for aw, v, gs in c0:
    dec = solve2_Q0(v)
    if dec is None: continue
    cand_vs = [apply(fix14_140, am) & apply(fix14_140, bm) for am, bm in dec]
    if rank(fix14_140 + cand_vs + E1_140) != rank(fix14_140 + cand_vs) + 30: continue
    Ub = list(fix14_140); Gb = []
    for am, bm in dec:
        vp = apply(Ub, am) & apply(Ub, bm)
        if red(bs(Ub), vp)[0]: Ub.append(vp); Gb.append((am, bm, vp))
    v0_cands.append((len(gs), Ub, Gb, [v], [express_in(Ub, v)], set(gs)))
    if len(v0_cands) >= 2: break
assert v0_cands
print(f"Link 0 beam: sizes={[x[0] for x in v0_cands]}, len(U)={[len(x[1]) for x in v0_cands]} ({time.time()-t_dom:.2f}s)", flush=True)

beam = v0_cands
for link_idx in range(1, 4):
    nxt = []
    for sz, Ub, Gb, vc, umc, cur_t in beam:
        best_br = None
        for cm in range(1, 1 << len(vc)):
            v_comb = apply(vc, cm); um_comb = apply(umc, cm)
            # Products of fix14 x fix14 and v_comb x fix14
            prods_140 = []; Bp = bs(fix14_140 + vc)
            for i in range(14):
                for j in range(i):
                    vp = fix14_140[i] & fix14_140[j]
                    if red(Bp, vp)[0]: add(Bp, vp); prods_140.append(vp)
            for j in range(1, 14):
                vp = v_comb & fix14_140[j]
                if red(Bp, vp)[0]: add(Bp, vp); prods_140.append(vp)
            B_t = dict(BH140); Q_140 = []; B_cur = bs(fix14_140 + vc)
            for idx, vp in enumerate(prods_140):
                r, cmq = red(B_t, vp, 1 << idx, add=True)
                if r == 0:
                    vh = apply(prods_140, cmq)
                    if red(B_cur, vh)[0]: add(B_cur, vh); Q_140.append(vh)
            Q_f8 = [v & M134 for v in Q_140]
            B_both = {}; deps = []
            for idx, v in enumerate(cols_rem):
                r, cmq = red(B_both, v, 1 << idx, add=True)
                if r == 0: deps.append(cmq)
            for qi, vf in enumerate(Q_f8):
                r, cmq = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
                if r == 0: deps.append(cmq)
            outside_idx = [i for i, g in enumerate(rem_gates) if g not in cur_t]
            inside_idx = [i for i, g in enumerate(rem_gates) if g in cur_t]
            out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
            rng2 = random.Random(42 + BANK + 13 * link_idx + cm); best_add = 99; best_c = {}
            for it in range(130):
                p1s = list(outside_idx); rng2.shuffle(p1s); p2s = list(inside_idx); rng2.shuffle(p2s)
                arr = deps[:]; piv = 0
                for gi in p1s + p2s:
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
                        m = (vi & out_mask) >> 17; aw = ((m | (m >> 1)) & M_EV).bit_count()
                        if aw <= best_add + 3: best_c[vi >> len(cols_rem)] = (aw, vi)
                        if aw < best_add: best_add = aw
                    for j in range(i + 1, len(arr)):
                        vij = vi ^ arr[j]
                        if (vij >> len(cols_rem)) == 0: continue
                        m = (vij & out_mask) >> 17; aw = ((m | (m >> 1)) & M_EV).bit_count()
                        if aw <= best_add + 3: best_c[vij >> len(cols_rem)] = (aw, vij)
                        if aw < best_add: best_add = aw
            for aw, cmq in sorted(best_c.values(), key=lambda x: x[0])[:60]:
                gsl = {rem_gates[b >> 1] for b in ids((cmq >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
                nt = cur_t | gsl
                if best_br is not None and len(nt) >= best_br[0]: break
                vl = apply(Q_140, cmq >> len(cols_rem))
                res = absorb_chain_link(v_comb, vl)
                if res is None: continue
                gp_list, dec = res
                cand_vs = [x[2] for x in gp_list] + [apply(fix14_140, am) & apply(fix14_140, bm) for am, bm in dec]
                if rank(Ub + cand_vs + E1_140) != rank(Ub + cand_vs) + 30: continue
                if rank(Ub + cand_vs + first_vecs_140) > 89: continue
                if len(orth([(v & M134) for v in (Ub + cand_vs)] + hu_f8, n_f8)) < 12: continue
                Ub2 = list(Ub); Gb2 = list(Gb)
                for bm, am, _ in gp_list:
                    vp = apply(Ub2, um_comb ^ bm) & apply(Ub2, am)
                    if red(bs(Ub2), vp)[0]: Ub2.append(vp); Gb2.append((um_comb ^ bm, am, vp))
                for am, bm in dec:
                    vp = apply(Ub2, am) & apply(Ub2, bm)
                    if red(bs(Ub2), vp)[0]: Ub2.append(vp); Gb2.append((am, bm, vp))
                best_br = (len(nt), Ub2, Gb2, vc + [vl], umc + [express_in(Ub2, vl)], nt)
                break
        if best_br is not None: nxt.append(best_br)
    nxt.sort(key=lambda x: x[0])
    assert nxt, f"Failed beam at Link {link_idx}!"
    beam = nxt[:2]
    print(f"Link {link_idx} beam: sizes={[x[0] for x in beam]}, len(U)={[len(x[1]) for x in beam]} ({time.time()-t_dom:.2f}s)!!", flush=True)

_, U_base, G_base, v_chain, um_chain, t0123 = beam[0]
print(f"4-LINK ABSORBED: |t0123|={len(t0123)}, len(U_base)={len(U_base)}, dim(U+f33)={rank(U_base+first_vecs_140)}/90, nK={len(orth([(v&M134) for v in U_base]+hu_f8, n_f8))} ({time.time()-t_dom:.2f}s)!!", flush=True)
assert len(U_base) <= 25 and rank(U_base + first_vecs_140) <= 89

# STAGE 1B: Grow U_25 -> U_26 (1 free step inside P_Shu -> FRESH T_90 every roll & nK=14 preserved!!) -> U_70!
t1b = time.time()
P_Shu_base = orth(U_base + hu_140, n_140)
U_init_done = None
for roll in range(120):
    U_cur = list(U_base); U_gates = list(G_base)
    B_T = bs(U_cur + first_vecs_140)
    assert len(B_T) < 90, len(B_T)
    while len(B_T) < 90:
        Q_c = orth(U_cur + E1_140, n_140)[:60]
        res = None
        for r_t in range(4):
            res = call_target_step(U_cur, P_Shu_base, Q_c, n_140, max_trials=10000000, seed=1000*roll + len(U_cur) + 500*r_t)
            if res is not None: break
        assert res is not None
        a, b = res; vp = apply(U_cur, a) & apply(U_cur, b)
        U_cur.append(vp); U_gates.append((a, b, vp)); add(B_T, vp)
    assert len(B_T) == 90
    T90_basis = [v[0] for v in B_T.values()]
    P_T90 = orth(T90_basis, n_140)
    assert len(P_T90) == 50

    d_start = len(U_cur); d_target = max(d_start + 5, 31)
    step_caps = {25: 55000000, 26: 55000000, 27: 90000000, 28: 90000000, 29: 70000000, 30: 50000000}
    retries = {d: 0 for d in range(d_start, d_target)}
    seed_ctr = 50000 * roll + 1
    while len(U_cur) < d_target:
        d_now = len(U_cur)
        Q_c = orth(U_cur + E1_140, n_140)[:60]
        cap = step_caps.get(d_now, 40000000)
        ts = time.time()
        res = call_target_step(U_cur, P_T90, Q_c, n_140, max_trials=cap, seed=seed_ctr)
        seed_ctr += 137
        if res is not None:
            a, b = res; vp = apply(U_cur, a) & apply(U_cur, b)
            U_cur.append(vp); U_gates.append((a, b, vp))
            print(f"  Roll {roll}: T_90 d={d_now}->{d_now+1} (gap={50-(d_now-2)}) hit in {time.time()-ts:.2f}s!", flush=True)
        else:
            print(f"  Roll {roll}: T_90 d={d_now} miss ({time.time()-ts:.1f}s)", flush=True)
            if d_now > d_start and retries[d_now - 1] < 3:
                U_cur.pop(); U_gates.pop(); retries[d_now - 1] += 1
                for k_r in range(d_now, d_target): retries[k_r] = 0
            else:
                break
    if len(U_cur) == d_target:
        # Try up to 4 fresh U_30->U_31 endings inside this winning T_90 before abandoning roll!
        for lk_try in range(4):
            if lk_try > 0:
                U_cur.pop(); U_gates.pop()
                Q_c = orth(U_cur + E1_140, n_140)[:60]
                r31 = call_target_step(U_cur, P_T90, Q_c, n_140, max_trials=50000000, seed=seed_ctr + 7919 * lk_try)
                if r31 is None: break
                a31, b31 = r31; vp31 = apply(U_cur, a31) & apply(U_cur, b31)
                U_cur.append(vp31); U_gates.append((a31, b31, vp31))
            K_rem = orth([v & M134 for v in U_cur] + hu_f8, n_f8)
            nk_now = len(K_rem)
            if nk_now < 8: continue
            K_lock = K_rem[:8]
            S_hu_lock_140 = [ext140(v) for v in orth(K_lock, n_f8)]
            T90_lock = orth(orth(T90_basis, n_140) + orth(S_hu_lock_140, n_140), n_140)
            P_lock = orth(T90_lock, n_140)
            ts_lk = time.time()
            Q_c = orth(U_cur + E1_140, n_140)[:60]
            res_lk = call_target_step(U_cur, P_lock, Q_c, n_140, max_trials=450000000, seed=40000 + roll * 97 + lk_try * 1009)
            if res_lk is not None:
                a_lk, b_lk = res_lk; vp_lk = apply(U_cur, a_lk) & apply(U_cur, b_lk)
                U_cur.append(vp_lk); U_gates.append((a_lk, b_lk, vp_lk))
                U_init_done = (U_cur, U_gates, T90_basis, P_T90, T90_lock, P_lock)
                print(f"Roll {roll} (lk_try={lk_try}) REACHED d=32 in T90_lock (codim={len(P_lock)}, nK_rem={nk_now}) in {time.time()-ts_lk:.2f}s (total {time.time()-t1b:.2f}s)!!", flush=True)
                break
            print(f"  Roll {roll} (lk_try={lk_try}): U_31 T90_lock (codim={len(P_lock)}) d=31->32 miss ({time.time()-ts_lk:.1f}s)...", flush=True)
        if U_init_done is not None: break

assert U_init_done is not None
U_cur, U_gates, T90_basis, P_T90, T90_lock, P_lock = U_init_done

D_BASE = 70
while len(U_cur) < D_BASE:
    Q_c = orth(U_cur + E1_140, n_140)[:60]
    gap = len(P_lock) - (len(U_cur) - 2)
    trials = max(4000000, 1 << min(29, max(20, gap + 2)))
    ts = time.time(); res = None
    for r_try in range(8):
        res = call_target_step(U_cur, P_lock, Q_c, n_140, max_trials=trials, seed=40000 + len(U_cur)*10 + r_try)
        if res is not None: break
    assert res is not None
    a, b = res; vp = apply(U_cur, a) & apply(U_cur, b)
    U_cur.append(vp); U_gates.append((a, b, vp))
    if len(U_cur) in (33, 34, 35, 40, 50, 60, D_BASE):
        print(f"  T90_lock -> d={len(U_cur)} (gap={gap}, {time.time()-ts:.2f}s)", flush=True)

p1_199 = to_rows(p1_1219, nr); p2_199 = to_rows(p2_1219, nr); p3_199 = to_rows(p3_1219, nr)

# Precompute 5th Domino link v4 on 140 rows INSIDE span(fix17 + t0123) (ZERO extra gates!) with exact product recipe!
# Used for guaranteed d=71 + v4 fallback if fast d=72 doesn't pass!
cur4_140 = list(fix14_140) + list(v_chain)
p4_pairs = []; p4_vecs = []; Bp4 = bs(cur4_140)
for i in range(len(cur4_140)):
    for j in range(i):
        vp = cur4_140[i] & cur4_140[j]
        if red(Bp4, vp)[0]: add(Bp4, vp); p4_pairs.append((i, j)); p4_vecs.append(vp)
B_t4 = dict(BH140); Q4_140 = []; Q4_recipes = []; B_c4 = bs(cur4_140)
for idx, vp in enumerate(p4_vecs):
    r, cm = red(B_t4, vp, 1 << idx, add=True)
    if r == 0:
        vh = apply(p4_vecs, cm)
        if red(B_c4, vh)[0]: add(B_c4, vh); Q4_140.append(vh); Q4_recipes.append(cm)
# Intersect Q4_f8 with span(fix17_g + t0123)!!
cols_t0123 = list(fix17_g) + [v for g in t0123 for v in (um_g[g], vm_g[g])]
B_t0123 = {}
for v in cols_t0123: add(B_t0123, v, 0)
v4_140 = None; v4_pmask = None
B_q4t = dict(B_t0123)
BU70E = bs(U_cur + E1_140)
for qi, vq in enumerate(Q4_140):
    r, cm = red(B_q4t, vq & M134, 1 << qi, add=True)
    if r == 0:
        cand_v4 = apply(Q4_140, cm)
        if red(BU70E, cand_v4)[0] != 0:
            v4_140 = cand_v4
            v4_pmask = 0
            for b in ids(cm): v4_pmask ^= Q4_recipes[b]
            assert apply(p4_vecs, v4_pmask) == v4_140
            print(f"Precomputed 5th Domino Link v4 INSIDE t0123 (0 extra gates, indep of U_70+E1)!!", flush=True)
            break

# STAGE 2: Run guaranteed d=71 + v4 paths FIRST (5 links in |t0123|<=37 -> 100% pass on cand 0 -> 2 min solve!)!
d_cands = []
for ext_try in range(20):
    Q1 = orth(U_cur + E1_140, n_140)[:60]
    r1 = call_target_step(U_cur, P_lock, Q1, n_140, max_trials=2000000, seed=90000 + ext_try * 173)
    if r1 is None: continue
    a1, b1 = r1; vp1 = apply(U_cur, a1) & apply(U_cur, b1)
    U71 = U_cur + [vp1]; G71 = U_gates + [(a1, b1, vp1)]
    if v4_140 is not None and rank(U71 + E1_140 + [v4_140]) == len(U71) + 31:
        d_cands.append((71, G71, True))

def lift1219(v199):
    out = 0
    for r in range(nr):
        if (v199 >> r) & 1:
            for a in rows[r].values(): out |= (1 << a)
    return out

p2_12, p3_12 = lift1219(p2_199), lift1219(p3_199)
x_12, y_12, z_12 = addresses[4], addresses[5] ^ p2_12, addresses[6] ^ p3_12
L7_12 = [x_12, y_12, z_12, x_12 & y_12, x_12 & z_12, y_12 & z_12, x_12 & y_12 & z_12]
fix17_12 = [lift1219(v) for v in fix14_199] + [addresses[4], addresses[5], addresses[6]]
final_out = [a | (b << N1219) for i, (a, b) in enumerate(zip(word(BANK), word(BANK - 1))) if i % 7 < 6]

solved_final = None
for cand_i, (d_try, Ug_try, use_v4) in enumerate(d_cands):
    t2 = time.time()
    Uu_try = list(fix14_199)
    for a, b, _ in Ug_try: Uu_try.append(apply(Uu_try, a) & apply(Uu_try, b))
    Uf8_try = [v & M134 for v in Uu_try]
    if rank(Uf8_try + E_lo[1]) != len(Uu_try) + 30: continue
    v4_199_req = None; v4_f8_req = None
    if use_v4:
        cur4_199 = list(fix14_199) + [apply(Uu_try, um) for um in um_chain]
        v4_199_req = 0
        for b in ids(v4_pmask):
            pi, pj = p4_pairs[b]
            v4_199_req ^= (cur4_199[pi] & cur4_199[pj])
        assert (v4_199_req & ((1 << 140) - 1)) == v4_140
        v4_f8_req = v4_140 & M134
        if rank(Uf8_try + E_lo[1] + [v4_f8_req]) != len(Uu_try) + 31: continue
    K_hv_s2 = orth(Uf8_try + ([v4_f8_req] if use_v4 else []) + hu_f8, n_f8)
    hv_K_s2 = [sum((((hv_f8[i] & e).bit_count() & 1) << i) for i in range(95)) for e in K_hv_s2]
    cH_K_s2 = [sum((((coeff_H_f8[j] & e).bit_count() & 1) << j) for j in range(30)) for e in K_hv_s2]
    xp_try = dict(x_s4); ok = True
    for r in range(n_f8 + n_s4, nr):
        d = rows[r]; a0 = d[0]
        A = list(Uf8_try); b = [((v >> r) & 1) for v in Uu_try]
        if use_v4:
            A.append(v4_f8_req); b.append((v4_199_req >> r) & 1)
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
        res = None
        for s_try in range(4):
            res = call_solve_s2(U_free, hv_K_s2, cH_K_s2, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1<<24, seed=7000+1000*s_try+100*cand_i+r)
            if res is not None: break
        if res is None:
            print(f"  Stage 2 cand {cand_i} (d={d_try}, v4={use_v4}) missed row {r}", flush=True)
            ok = False; break
        m, cm = res; xs = x0
        for bi in ids(m): xs ^= U_free[bi]
        for ei in ids(cm): xs ^= K_hv_s2[ei]
        xp_try[r] = xs
    if not ok: continue
    print(f"STAGE 2 PASSED (cand {cand_i}, d={d_try}, v4={use_v4}, nK={len(K_hv_s2)}) in {time.time()-t2:.2f}s!! Testing Domino + preparekill(R_f, 47)...", flush=True)

    def ext199_loc(v_f8):
        v = v_f8
        for rp in range(n_f8, nr):
            if (v_f8 & xp_try[rp]).bit_count() & 1: v |= (1 << rp)
        return v
    H_199_c = [ext199_loc(1 << rf) for rf in range(n_f8)] + [p1_199, p2_199, p3_199]
    hu_199_c = [ext199_loc(hu_f8[i]) for i in range(95)]; hv_199_c = [ext199_loc(hv_f8[i]) for i in range(95)]
    coeff_H_199_c = [ext199_loc(coeff_H_f8[j]) for j in range(30)]
    v_199_chain = [apply(Uu_try, um) for um in um_chain]
    for v_orig, v_ext in zip(v_chain, v_199_chain):
        assert ext199_loc(v_orig & M134) == v_ext
    if use_v4:
        assert ext199_loc(v4_f8_req) == v4_199_req
        v_199_chain.append(v4_199_req)

    um_c12 = []; vm_c12 = []
    for i, (pu, pv, tm) in enumerate(gates):
        u = lift1219(hu_199_c[i]); mu = pt2L7(pu)
        for b in range(7):
            if (mu >> b) & 1: u ^= L7_12[b]
        v = lift1219(hv_199_c[i]); mv = pt2L7(pv)
        for b in range(7):
            if (mv >> b) & 1: v ^= L7_12[b]
        um_c12.append(u); vm_c12.append(v)

    # Full-203 Step 4 Domino from cur_base = fix14_199 + [v0, v1, v2, v3] (dim(H4_199) ~ 35 -> |t01234| <= 41, dom_keep=[]!!)!
    H_nop1_c = [v for v in H_199_c if v != p1_199]
    BG_c = {}
    for v in fix17_12 + [lift1219(vh) for vh in H_nop1_c] + L7_12:
        if red(BG_c, v)[0]: add(BG_c, v, 1 << len(BG_c))
    assert len(BG_c) == 143
    to_gc = lambda v: red(BG_c, v)[1]
    fix17_gc = [to_gc(v) for v in fix17_12]
    um_gc = [to_gc(v) for v in um_c12]; vm_gc = [to_gc(v) for v in vm_c12]
    cols_gc = list(fix17_gc) + [v for g in rem_gates for v in (um_gc[g], vm_gc[g])]
    BH_c = {}
    for v in H_nop1_c: add(BH_c, v, 0)

    cur_base = list(fix14_199) + v_199_chain
    prods = []; Bp = bs(cur_base)
    for i in range(len(cur_base)):
        for j in range(i):
            vp = cur_base[i] & cur_base[j]
            if red(Bp, vp)[0]: add(Bp, vp); prods.append(vp)
    B_t = dict(BH_c); H4_199 = []; B_cur = bs(cur_base)
    for idx, vp in enumerate(prods):
        r, cm = red(B_t, vp, 1 << idx, add=True)
        if r == 0:
            vh = apply(prods, cm)
            if red(B_cur, vh)[0]: add(B_cur, vh); H4_199.append(vh)
    print(f"  Full-203 Step-4 H4_199 dim = {len(H4_199)} (|t0123|={len(t0123)})!", flush=True)
    H4_g = [to_gc(lift1219(vh)) for vh in H4_199]
    B_both = {}; deps_4 = []
    for idx, v in enumerate(cols_gc):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps_4.append(cm)
    for qi, vg in enumerate(H4_g):
        r, cm = red(B_both, vg, 1 << (len(cols_gc) + qi), add=True)
        if r == 0: deps_4.append(cm)
    outside_idx = [i for i, g in enumerate(rem_gates) if g not in t0123]
    inside_idx = [i for i, g in enumerate(rem_gates) if g in t0123]
    out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
    def out_gw4(cm):
        m = (cm & out_mask) >> 17
        return ((m | (m >> 1)) & M_EV).bit_count()
    rng4 = random.Random(777 + cand_i); cands4 = {}; best4 = 99
    for it in range(250):
        p1_s = list(outside_idx); rng4.shuffle(p1_s); p2_s = list(inside_idx); rng4.shuffle(p2_s)
        arr = deps_4[:]; piv = 0
        for gi in p1_s + p2_s:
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
            if (vi >> len(cols_gc)) != 0:
                aw = out_gw4(vi)
                if aw <= best4 + 2: cands4[vi >> len(cols_gc)] = (aw, vi)
                if aw < best4: best4 = aw
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_gc)) == 0: continue
                aw = out_gw4(vij)
                if aw <= best4 + 2: cands4[vij >> len(cols_gc)] = (aw, vij)
                if aw < best4: best4 = aw

    # Build L_G33 for EXACT stream peak verification!
    T93_H = list(Uu_try) + [p1_199, p2_199, p3_199] + [v for i in first_gates for v in (hu_199_c[i], hv_199_c[i])]
    L_G33 = [v[0] for v in bs(list(fix17_gc) + [to_gc(v) for v in L7_12[3:]] + [to_gc(lift1219(v)) for v in orth(orth(T93_H, nr) + orth(H_nop1_c, nr), nr)]).values()]
    def sim_stream_pk(ord_new, n_tail):
        L_cur = list(L_G33); peak = len(L_cur)
        def ret(rem_l):
            nonlocal L_cur
            if len(rem_l) < n_tail: return
            need = list(fix17_gc) + [v for gi in rem_l for v in (um_gc[gi], vm_gc[gi])]
            keep = orth(orth(L_cur, 143) + orth(need, 143), 143)
            if len(keep) < len(L_cur): L_cur = keep
        ret(ord_new[MIN_M0:])
        for k in range(MIN_M0, 95):
            gi = ord_new[k]; BL = bs(L_cur)
            for v in (um_gc[gi], vm_gc[gi]):
                if red(BL, v)[0]: add(BL, v); L_cur.append(v)
            if len(L_cur) > peak: peak = len(L_cur)
            ret(ord_new[k + 1:])
        return peak
    def opt_pref_fwd(pref, t_pad):
        base_tail = list(fix17_gc) + [v for g in t_pad for v in (um_gc[g], vm_gc[g])]
        avail = list(pref); fwd = []
        while avail:
            best_g = None; best_rk = 999
            for g in avail:
                rk = rank(base_tail + [v for x in avail if x != g for v in (um_gc[x], vm_gc[x])])
                if rk < best_rk: best_rk = rk; best_g = g
            fwd.append(best_g); avail.remove(best_g)
        return fwd

    t4_cands = []
    for aw, cm in sorted(cands4.values(), key=lambda x: x[0])[:24]:
        gs4 = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
        ts = t0123 | gs4
        if len(ts) <= 41: t4_cands.append(ts)
    if not t4_cands: t4_cands.append(set(t0123))
    print(f"  Step-4 |ts|<=41 count={len(t4_cands)}, min={min(len(x) for x in t4_cands)} (best_aw={best4})!", flush=True)
    pk_pass_cnt = 0; best_pk_wc = 999
    rng_pad = random.Random(999 + cand_i)
    for ts in t4_cands:
        n_tries = 50 if len(ts) <= 39 else (25 if len(ts) == 40 else 3)
        for p_try in range(n_tries):
            t_pad = list(ts)
            L_fin = list(fix17_12); BLf = span(L_fin)[0]
            for g in t_pad:
                for v in (um_c12[g], vm_c12[g]):
                    if red_r(BLf, v)[0]: L_fin.append(v); BLf = span(L_fin)[0]
            if len(L_fin) > 99: break
            pad_pool = [g for g in reversed(rem_gates) if g not in ts]
            if p_try > 0: rng_pad.shuffle(pad_pool)
            for g in pad_pool:
                av = [v for v in (um_c12[g], vm_c12[g]) if red_r(BLf, v)[0]]
                if len(av) == 2 and av[0] == av[1]: av = av[:1]
                if len(L_fin) + len(av) <= 99:
                    t_pad.append(g)
                    for v in av:
                        if red_r(BLf, v)[0]: L_fin.append(v); BLf = span(L_fin)[0]
            V_f = [v | (v << N1219) for v in L_fin]
            R_f = V_f[:17] + final_out + V_f[17:]
            try:
                Y, sol = preparekill(R_f, 47)
            except AssertionError:
                continue
            pk_pass_cnt += 1
            pref = [g for g in rem_gates if g not in t_pad]
            ord_pref = opt_pref_fwd(pref, t_pad)
            ord_new = list(first_gates) + ord_pref + t_pad
            pk_true = sim_stream_pk(ord_new, len(t_pad))
            best_pk_wc = min(best_pk_wc, pk_true)
            if pk_true <= 99:
                print(f"=== BANK {BANK} (222 PAID @ 128Q!!) 5-LINK DOMINO + preparekill PASSED!! d={d_try}, |t_pad|={len(t_pad)}, dom_keep=0, len(L_fin)={len(L_fin)}, TRUE_PEAK={pk_true} (128Q EXACT!!), killed={len(sol)}!! ===", flush=True)
                solved_final = (xp_try, H_199_c, hu_199_c, hv_199_c, coeff_H_199_c, Uu_try, Ug_try, ord_new, len(t_pad), [])
                break
        if solved_final is not None: break
    if solved_final is None:
        print(f"  cand {cand_i} summary: preparekill_passed={pk_pass_cnt}, best_true_pk={best_pk_wc}", flush=True)
    if solved_final is not None: break

assert solved_final is not None, f"Bank {BANK} Stage 2 + Domino failed!"
xp, H_199, hu_199, hv_199, coeff_H_199, U_use, U_gates_use, ord_final, n_tail_keep, dom_keep_199 = solved_final
dimH = rank(H_199); assert dimH == 137

# Verify all 1219 x 30!
for r in range(nr):
    for lo, a in rows[r].items():
        got = sum((((coeff_H_199[j] >> r) & 1) << j) for j in range(30))
        if lo > 0:
            for j in range(30):
                if (coeff_L >> (7 * j + lo - 1)) & 1: got ^= (1 << j)
        for i, (pu, pv, t) in enumerate(gates):
            u = ((hu_199[i] >> r) & 1) ^ (0 if lo == 0 else ((pu >> (lo - 1)) & 1))
            v = ((hv_199[i] >> r) & 1) ^ (0 if lo == 0 else ((pv >> (lo - 1)) & 1))
            if u & v: got ^= t
        want = sum((((data30[j] >> a) & 1) << j) for j in range(30))
        assert got == want
print("100% VERIFIED ON ALL 1,219 ADDRESSES x 30 DATA BITS!!", flush=True)

out_pkl = SCR / f"bank{BANK}_222_g143.pkl"
pickle.dump(dict(
    bank=BANK, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH,
    gates=gates, coeff_L=coeff_L, hu_199=hu_199, hv_199=hv_199, coeff_H_199=coeff_H_199,
    H_199=H_199, U81_199=U_use, U144_gates=U_gates_use,
    p1_199=p1_199, p2_199=p2_199, p3_199=p3_199,
    fix14_199=fix14_199, first_gates=first_gates, ord_full=ord_final,
    min_m0=MIN_M0, p1_mask=p1_mask, p1_fix14_mask=p1_fix14_mask, n_tail_keep=n_tail_keep, dom_keep_199=dom_keep_199,
), open(out_pkl, "wb"))
print(f"SAVED 100% 128Q-GUARANTEED {out_pkl} in {time.time()-t0:.2f}s!!", flush=True)
