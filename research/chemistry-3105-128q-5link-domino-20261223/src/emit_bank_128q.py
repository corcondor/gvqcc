import sys, os, random, time, pickle, subprocess, json
from pathlib import Path

os.chdir(r"C:\Users\81808\.openclaw\gvqcc\research\gdrive_1b2BIJ\extracted\ANGLE\Research\Width")
sys.path.insert(0, r"C:\Users\81808\.openclaw\gvqcc\research\gdrive_1b2BIJ\extracted\ANGLE\Research\Width")
sys.path.insert(0, r"C:\Users\81808\.openclaw\gvqcc\research\gdrive_1b2BIJ\extracted\ANGLE\Research\Bank8")
from rebuild import NativeKMB, Op, preparekill, bits, lin, reduce as red_r, span, redx, one, cx, cz, transpose, word, addresses, M as M1219, N as N1219, check as check_kmb
from inner import bs, add, red, orth, apply, rank, ids

SCR = Path(r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch")
TARGET_EXE = str(SCR / "target_step_omp.exe")
ALG3A_EXE = str(SCR / "solve_3a_alg.exe")

BANK = int(sys.argv[1]) if len(sys.argv) > 1 else 7
PKL_PATH = Path(sys.argv[2]) if len(sys.argv) > 2 else (SCR / f"bank{BANK}_224_g145.pkl")
OUT_KMB = Path(sys.argv[3]) if len(sys.argv) > 3 else (SCR / f"angle_k_{BANK}_224_128q.kmb")

t0 = time.time()
D = pickle.load(open(PKL_PATH, "rb"))
rows = D['rows']; nr = D['nr']; dimH = D['dimH']
gates = D['gates']; coeff_L = D['coeff_L']
hu_195 = D['hu_199']; hv_195 = D['hv_199']; coeff_H_195 = D['coeff_H_199']
H_195 = D['H_199']; U_195 = D['U81_199']; U144_gates = D['U144_gates']
p1_195 = D['p1_199']; p2_195 = D['p2_199']; p3_195 = D['p3_199']
fix14_195 = D['fix14_199']; ord_full = D['ord_full']; min_m0 = D['min_m0']; p1_mask = D['p1_mask']
first_gates = ord_full[:min_m0]

print(f"Loaded {PKL_PATH}: Bank {BANK}, nr={nr}, dimH={dimH}, min_m0={min_m0}, target PAID={dimH - 14 + 4 + 95} @ 128Q", flush=True)

def call_target_step(U_vecs, P_checks, Q_checks, n_bits, max_trials=50000000, seed=42):
    d = len(U_vecs); m = len(P_checks); q = len(Q_checks)
    assert m <= 128 and q <= 64 and d <= 128, (d, m, q)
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

def lift1219(v195):
    out = 0
    for r in range(nr):
        if (v195 >> r) & 1:
            for a in rows[r].values(): out |= (1 << a)
    return out

p1_1219 = lift1219(p1_195); p2_1219 = lift1219(p2_195); p3_1219 = lift1219(p3_195)
x_1219 = addresses[4]; y_1219 = addresses[5] ^ p2_1219; z_1219 = addresses[6] ^ p3_1219
L7_1219 = [x_1219, y_1219, z_1219, x_1219 & y_1219, x_1219 & z_1219, y_1219 & z_1219, x_1219 & y_1219 & z_1219]

lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt7_to_L7(pt7): return red(B7, pt7)[1]

# Build mixed 1219-bit controls u_mix, v_mix for all 95 gates
u_mix = []; v_mix = []
for i, (pu, pv, tm) in enumerate(gates):
    u = lift1219(hu_195[i]); mu = pt7_to_L7(pu)
    for b in range(7):
        if (mu >> b) & 1: u ^= L7_1219[b]
    v = lift1219(hv_195[i]); mv = pt7_to_L7(pv)
    for b in range(7):
        if (mv >> b) & 1: v ^= L7_1219[b]
    u_mix.append(u); v_mix.append(v)

# STEP 1: Grow L_H (U_195 + p1, p2, p3 -> dim 77) inside T93 = U_195 + p1,p2,p3 + first_gates (dim <= 93)!
# Note: during this phase, L7 (4 gates) hasn't been created yet -> live total <= 93 + 3 = 96 <= 99 (125Q)!
T93_CKPT = SCR / f"bank{BANK}_{dimH - 14 + 4 + 95}_t93.pkl"
pkl_mtime = PKL_PATH.stat().st_mtime
if T93_CKPT.exists():
    ck = pickle.load(open(T93_CKPT, "rb"))
    if ck.get("pkl_mtime") == pkl_mtime and ck.get("bank") == BANK:
        L_H = ck["L_H"]; A_H = ck["A_H"]; pre_p_ops = ck["pre_p_ops"]; dimT93 = len(L_H)
        print(f"Loaded Stage 3A checkpoint {T93_CKPT}: len(L_H)={len(L_H)}/{dimT93}", flush=True)
    else:
        ck = None
else:
    ck = None

P_H_full = orth(H_195, nr)
if ck is None:
    L_H = list(U_195) + [p1_195, p2_195, p3_195]
    A_H = list(L_H)
    first_vecs_195 = [v for i in first_gates for v in (hu_195[i], hv_195[i])]
    BT93 = bs(L_H + first_vecs_195)
    dimT93 = len(BT93)
    print(f"Stage 3A: len(L_H)={len(L_H)}, dimT93={dimT93} (<=93; after retiring p1 -> <=92 + 7 = 99 = 128Q!)", flush=True)
    assert dimT93 <= 93, f"dimT93={dimT93} > 93!"

    pre_p_ops = []
    # Use any spare dims (< 93) with FREE H-steps!
    while dimT93 < 93:
        Q_c = orth([v[0] for v in BT93.values()], nr)[:60]
        res = call_target_step(L_H, P_H_full, Q_c, nr, max_trials=500000, seed=8000 + len(L_H))
        assert res is not None
        a, b = res; vx = apply(L_H, a); vy = apply(L_H, b); vp = vx & vy
        L_H.append(vp); A_H.append(vp); add(BT93, vp); dimT93 = len(BT93)
        pre_p_ops.append((vx, vy, vp))

    T93_basis = [v[0] for v in BT93.values()]
    P_T93 = orth(T93_basis, nr)

    # FAST ALGEBRAIC FIBER-DECOMPOSED JUMP (74 -> 81, gap 27 instead of 34 -> ~230x faster!)
    if len(L_H) <= 78 and len(L_H) < dimT93:
        t_alg = time.time()
        U_sq = [v[0] for v in bs(list(U_195) + [p1_195] + [U_195[i] & U_195[j] for i in range(len(U_195)) for j in range(i)]).values()]
        n_usq = len(U_sq)
        idx_p2 = []; Bp2 = {}
        for i, u in enumerate(U_195):
            if red(Bp2, p2_195 & u)[0]: add(Bp2, p2_195 & u); idx_p2.append(i)
        idx_p3 = []; Bp3 = {}
        for i, u in enumerate(U_195):
            if red(Bp3, p3_195 & u)[0]: add(Bp3, p3_195 & u); idx_p3.append(i)
        n_p2, n_p3 = len(idx_p2), len(idx_p3)
        full_basis = list(U_sq) + [p2_195 & U_195[i] for i in idx_p2] + [p3_195 & U_195[i] for i in idx_p3] + [p2_195 & p3_195]
        BF = {}
        for i, v in enumerate(full_basis): add(BF, v, 1 << i)
        def coords_fb(v):
            r, c = red(BF, v); assert r == 0; return c
        P_hi_usq = orth([coords_fb(v) for v in list(U_195) + [p1_195]], n_usq)
        assert len(P_hi_usq) <= 128
        pi_hi = [sum((((p >> b) & 1) << pi) for pi, p in enumerate(P_hi_usq)) for b in range(n_usq)]
        def phi_hi(v): return apply(pi_hi, coords_fb(v) & ((1 << n_usq) - 1))

        B_LH_loc = bs(L_H); T_mod = []
        for v in T93_basis:
            if red(B_LH_loc, v)[0]: add(B_LH_loc, v); T_mod.append(v)
        P_sq = orth(full_basis, nr)
        B_psq = {}; T_in_sq = []
        for idx, v in enumerate(T_mod):
            img = sum((((v & p).bit_count() & 1) << pi) for pi, p in enumerate(P_sq))
            r, cm = red(B_psq, img, 1 << idx, add=True)
            if r == 0: T_in_sq.append(apply(T_mod, cm))
        p23_bit = n_usq + n_p2 + n_p3
        t_with_23 = [t for t in T_in_sq if (coords_fb(t) >> p23_bit) & 1]
        if t_with_23:
            t0_v = t_with_23[0]
            T_dir = [t ^ (t0_v if ((coords_fb(t) >> p23_bit) & 1) else 0) for t in T_in_sq if t != t0_v]
            T_list = [t0_v] + T_dir
            nT = len(T_dir)
            B2m = {}; K_p2 = []
            for i, u in enumerate(U_195[1:]):
                img = (coords_fb(p2_195 & u) >> (n_usq + 1)) & ((1 << (n_p2 - 1)) - 1)
                r, cm = red(B2m, img, 1 << i, add=True)
                if r == 0: K_p2.append(apply(U_195[1:], cm))
            B3m = {}; K_p3 = []
            for i, u in enumerate(U_195[1:]):
                img = (coords_fb(p3_195 & u) >> (n_usq + n_p2 + 1)) & ((1 << (n_p3 - 1)) - 1)
                r, cm = red(B3m, img, 1 << i, add=True)
                if r == 0: K_p3.append(apply(U_195[1:], cm))
            b0_list = []; a0_list = []
            for t in T_list:
                tp2 = (coords_fb(t) >> (n_usq + 1)) & ((1 << (n_p2 - 1)) - 1)
                r2, cm2 = red(B2m, tp2); assert r2 == 0
                b0_list.append(apply(U_195[1:], cm2))
                tp3 = (coords_fb(t) >> (n_usq + n_p2 + 1)) & ((1 << (n_p3 - 1)) - 1)
                r3, cm3 = red(B3m, tp3); assert r3 == 0
                a0_list.append(apply(U_195[1:], cm3))

            nK3, nK2 = len(K_p3), len(K_p2)
            # Adaptive n_want: reach gap <= 27 for target_step_omp (81 on nr=195, 85 on nr=203)!
            target_alg_len = max(81, len(P_T93) - 25)
            n_want = min(max(6, target_alg_len - len(L_H)), len(T_list), dimT93 - len(L_H))
            M64 = (1 << 64) - 1
            fmt2 = lambda x: f"{x & M64:x} {x >> 64:x}"
            lines = [f"{nK3} {nK2} {nT} {n_want} 15000000000 {4242 + BANK:x}"]
            for i in range(nK2):
                lines.append(" ".join(fmt2(phi_hi(K_p3[j] & K_p2[i])) for j in range(nK3)))
            lines.append(" ".join(fmt2(phi_hi(p1_195 & K_p2[i])) for i in range(nK2)))
            lines.append(" ".join(fmt2(phi_hi(K_p3[j] & p1_195)) for j in range(nK3)))
            for q in range(nT + 1):
                lines.append(fmt2(phi_hi(T_list[q])))
                lines.append(fmt2(phi_hi(a0_list[q] & p1_195)))
                lines.append(" ".join(fmt2(phi_hi(K_p3[j] & b0_list[q])) for j in range(nK3)))
                lines.append(fmt2(phi_hi(p1_195 & b0_list[q])))
                lines.append(" ".join(fmt2(phi_hi(a0_list[q] & K_p2[i])) for i in range(nK2)))
                lines.append(" ".join(fmt2(phi_hi(a0_list[q] & b0_list[q2])) for q2 in range(nT + 1)))
            print(f"Stage 3A Algebraic Fiber Jump: nK3={nK3}, nK2={nK2}, n_eq={len(P_hi_usq)} (EXACT GAP={len(P_hi_usq)-nK3-1}!), seeking {n_want} hits...", flush=True)
            proc = subprocess.Popen([ALG3A_EXE], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
            proc.stdin.write("\n".join(lines) + "\n")
            proc.stdin.close()
            for line in proc.stdout:
                toks = line.strip().split()
                if len(toks) < 5: continue
                tm = int(toks[0], 16); d1 = int(toks[1]); bm = int(toks[2], 16)
                sm = int(toks[3], 16) | (int(toks[4], 16) << 64)
                a0_v = a0_list[0] ^ apply(a0_list[1:], tm)
                b0_v = b0_list[0] ^ apply(b0_list[1:], tm)
                a_ker_v = apply(K_p3, sm & ((1 << nK3) - 1))
                c1 = (sm >> nK3) & 1
                b_ker_v = apply(K_p2, bm)
                vx = a0_v ^ a_ker_v ^ (p1_195 if c1 else 0) ^ p2_195
                vy = b0_v ^ b_ker_v ^ (p1_195 if d1 else 0) ^ p3_195
                vp = vx & vy
                assert red(BT93, vp)[0] == 0 and red(bs(A_H), vp)[0] != 0
                L_H.append(vp); A_H.append(vp)
                pre_p_ops.append((vx, vy, vp))
                print(f"  ALG HIT -> len(L_H)={len(L_H)}/{dimT93} ({time.time()-t_alg:.2f}s)", flush=True)
            proc.wait()
            assert proc.returncode == 0

    while len(L_H) < dimT93:
        Q_c = orth(A_H, nr)[:60]
        gap = len(P_T93) - (len(L_H) - 2)
        trials = max(10000000, 1 << min(30, max(20, gap + 2)))
        t_s = time.time()
        res = None
        for r_try in range(8):
            res = call_target_step(L_H, P_T93, Q_c, nr, max_trials=trials, seed=9000 + len(L_H) + 1000 * r_try)
            if res is not None: break
        assert res is not None, f"Stage 3A failed at len(L_H)={len(L_H)}, gap={gap}!"
        a, b = res; vx = apply(L_H, a); vy = apply(L_H, b); vp = vx & vy
        assert red(bs(A_H), vp)[0] != 0 and red(BT93, vp)[0] == 0
        L_H.append(vp); A_H.append(vp)
        pre_p_ops.append((vx, vy, vp))
        print(f"  T93 grow -> len(L_H)={len(L_H)}/{dimT93} (gap={gap}, {time.time()-t_s:.2f}s)", flush=True)
    pickle.dump(dict(bank=BANK, pkl_mtime=pkl_mtime, L_H=L_H, A_H=A_H, pre_p_ops=pre_p_ops), open(T93_CKPT, "wb"))
    print(f"Saved Stage 3A checkpoint {T93_CKPT} (t={time.time()-t0:.2f}s)", flush=True)

# STEP 2: Retire p1 (93 -> 92 H-wires), build 4 L7 gates (92 + 3 + 4 = 99 = 128Q!),
# then stream ord_full[0..94] in FULL G_145 space (keeping peak <= 99 = 128Q!!)
# Represent every live wire in G_145 as a 1219-bit vector, and track H-subspace inside span(L_G)!
fix14_1219 = [lift1219(v) for v in fix14_195]
fix17_1219 = fix14_1219 + [addresses[4], addresses[5], addresses[6]]
# Basis of G_146 (146 dims = 139 H + 7 L7) for fast projection and intersection!
# Put H_195 (139 dims) in bits 0..138 and L7 (7 dims) in bits 139..145!!
# Wait: H_195 has p1, p2, p3, and L7 = [x, y, z, xy, xz, yz, xyz] is linearly independent of H_195!
H_basis_195 = []
BH195 = {}
for v in H_195:
    if red(BH195, v)[0]: add(BH195, v, 1 << len(H_basis_195)); H_basis_195.append(v)
assert len(H_basis_195) == dimH
dimG_full = dimH + 7
BG146 = {}
for idx, v in enumerate([lift1219(vh) for vh in H_basis_195] + L7_1219):
    assert red(BG146, v)[0] != 0
    add(BG146, v, 1 << idx)
assert len(BG146) == dimG_full

def to_g(v1219):
    rem, c = red(BG146, v1219)
    assert rem == 0
    return c
def from_g_H(c146):
    assert (c146 >> dimH) == 0
    return apply(H_basis_195, c146)
def from_g_1219(c146):
    v = lift1219(apply(H_basis_195, c146 & ((1 << dimH) - 1)))
    for b in range(7):
        if (c146 >> (dimH + b)) & 1: v ^= L7_1219[b]
    return v

def intersect_g(S1, S2):
    return orth(orth(S1, dimG_full) + orth(S2, dimG_full), dimG_full)

# Current live G-space AFTER retiring p1 and building 4 L7 gates:
# L_H without p1: basis of L_H cap span(H_f8 + p2 + p3)!
H_nop1_195 = [v for v in H_195 if v != p1_195]
L_H_nop1 = orth(orth(L_H, nr) + orth(H_nop1_195, nr), nr)
assert len(L_H_nop1) == 92, f"Expected 92 after retiring p1, got {len(L_H_nop1)}"

L_G = [to_g(v) for v in fix17_1219]
BLG = bs(L_G)
for v in L7_1219[3:] + [lift1219(vh) for vh in L_H_nop1]:
    c = to_g(v)
    if red(BLG, c)[0]: add(BLG, c); L_G.append(c)
assert len(L_G) == 99, f"Expected 99 live wires after L7, got {len(L_G)}"
print(f"After retiring p1 + building 4 L7 gates: len(L_G)={len(L_G)} (128Q EXACT!)", flush=True)

fix17_g = [to_g(v) for v in fix17_1219]
um_g = [to_g(v) for v in u_mix]; vm_g = [to_g(v) for v in v_mix]

# Helper: extract all pure-H vectors inside span(L_G) (i.e. bits 139..145 == 0)!
def pure_H_of_LG(LG_list):
    # Find combinations of LG_list whose top 7 bits (139..145) are 0!
    B_top = {}; res_195 = []
    for idx, c in enumerate(LG_list):
        top = c >> dimH
        if top == 0:
            res_195.append(from_g_H(c))
        else:
            r, cm = red(B_top, top, 1 << idx, add=True)
            if r == 0:
                comb = apply(LG_list, cm)
                res_195.append(from_g_H(comb))
    return res_195

stream_events = []  # ('m', gi), ('r', keep_g_list), ('p', vx_195, vy_195, vp_195)
peak_G = len(L_G)
# Execute first min_m0 gates!
BLG = bs(L_G)
for gi in ord_full[:min_m0]:
    assert red(BLG, um_g[gi])[0] == 0 and red(BLG, vm_g[gi])[0] == 0
    stream_events.append(('m', gi))

N_TAIL_KEEP = D.get('n_tail_keep', 40)
dom_keep_199 = D.get('dom_keep_199', [])
dom_keep_g = [to_g(lift1219(v)) for v in dom_keep_199]
def do_retire(rem_list, min_keep_len=50, force_end=False):
    global L_G
    if not force_end and (len(A_H) == dimH or len(rem_list) < N_TAIL_KEEP):
        return  # Keep entire domino-verified tail_keep (len <= 99 = 128Q) intact for final n=47 retire!
    need = list(fix17_g) + dom_keep_g + [v for gi in rem_list for v in (um_g[gi], vm_g[gi])]
    keep_cap = intersect_g(L_G, need)
    new_LG = list(fix17_g); BN = bs(new_LG)
    for c in keep_cap:
        if red(BN, c)[0]: add(BN, c); new_LG.append(c)
    if len(new_LG) < len(L_G) and len(new_LG) >= min_keep_len:
        stream_events.append(('r', list(new_LG)))
        L_G = new_LG

do_retire(ord_full[min_m0:])
print(f"After first {min_m0} m-gates & retire: len(L_G)={len(L_G)} (Q={len(L_G)+29})", flush=True)

for idx_k in range(min_m0, 95):
    gi = ord_full[idx_k]
    BLG = bs(L_G)
    add_g = []
    BT_g = dict(BLG)
    for v in (um_g[gi], vm_g[gi]):
        if red(BT_g, v)[0]: add(BT_g, v); add_g.append(v)
    if add_g:
        Target_G = list(L_G) + add_g
        assert len(Target_G) <= 99, f"Exceeded 99 at idx_k={idx_k}: len(L_G)={len(L_G)}, add={len(add_g)}"
        # Pure-H part of Target_G (all 195-row vectors in span(Target_G) cap H)!
        Target_H_195 = pure_H_of_LG(Target_G)
        P_tgt = orth(Target_H_195, nr)
        # Grow pure-H inside Target_H_195 using pure_H_of_LG(L_G)!
        while len(L_G) < len(Target_G):
            LH_cur = pure_H_of_LG(L_G)
            # Ensure new vector is NOT in A_H!
            Q_c = orth(A_H, nr)[:60]
            gap = len(P_tgt) - (len(LH_cur) - 2)
            trials = max(2000000, 1 << min(29, max(18, gap + 4)))
            res = None
            for r_try in range(6):
                res = call_target_step(LH_cur, P_tgt, Q_c, nr, max_trials=trials, seed=20000 + idx_k * 100 + len(L_G) + 1000 * r_try)
                if res is not None: break
            assert res is not None, f"Stream step failed at idx_k={idx_k}, len(LH)={len(LH_cur)}, codim={len(P_tgt)}, gap={gap}!"
            a, b = res; vx = apply(LH_cur, a); vy = apply(LH_cur, b); vp = vx & vy
            assert red(bs(A_H), vp)[0] != 0
            cg = to_g(lift1219(vp))
            assert red(bs(L_G), cg)[0] != 0 and red(bs(Target_G), cg)[0] == 0
            L_G.append(cg); A_H.append(vp)
            peak_G = max(peak_G, len(L_G))
            stream_events.append(('p', vx, vy, vp))
    # Verify both controls of gi are now in L_G!
    BLG = bs(L_G)
    assert red(BLG, um_g[gi])[0] == 0 and red(BLG, vm_g[gi])[0] == 0
    stream_events.append(('m', gi))
    do_retire(ord_full[idx_k + 1:])
    if (idx_k - min_m0) % 10 == 0 or idx_k == 94:
        print(f"  done={idx_k+1:2d}/95: len(L_G)={len(L_G):2d}, peak_G={peak_G} (Q={peak_G+29}), len(A_H)={len(A_H)}/{dimH}", flush=True)

# If any coeff_H_195 or dom_keep_199 directions aren't in A_H yet, finish them in H_195!
BA = bs(A_H)
while any(red(BA, ch)[0] != 0 for ch in coeff_H_195) or any(red(BA, dk)[0] != 0 for dk in dom_keep_199):
    if len(L_G) >= 99:
        do_retire([], min_keep_len=17, force_end=True)
    LH_cur = pure_H_of_LG(L_G)
    Q_c = orth(A_H, nr)[:60]
    res = call_target_step(LH_cur, P_H_full, Q_c, nr, max_trials=2000000, seed=50000 + len(A_H))
    assert res is not None
    a, b = res; vx = apply(LH_cur, a); vy = apply(LH_cur, b); vp = vx & vy
    L_G.append(to_g(lift1219(vp))); A_H.append(vp); add(BA, vp)
    peak_G = max(peak_G, len(L_G))
    stream_events.append(('p', vx, vy, vp))

print(f"ALL 95 GATES STREAMED!! peak_G={peak_G} (Q={peak_G+29}), total H-wires={len(A_H)} (PAID={len(A_H)-14+4+95}), t={time.time()-t0:.2f}s", flush=True)

# STEP 3: EMIT REAL .KMB AND VERIFY WITH rebuild.check (BOTH DIRECTIONS + ALL HMR PHASES)!!
p7 = json.loads(Path(f"parameters_{BANK}.json").read_text())
t_kmb = NativeKMB.parse(bytes.fromhex(p7['S']['blank']))
w_out = [11 + i + (i // 6) for i in range(30)]
fixed_q = [None, *range(4), *range(7, 11), 17, 24, 31, 38, 45, 4, 5, 6]
tags_ops = [cx(p - 1, p) for p in fixed_q[9:14]]
O = tags_ops[:]

# Creation order of ALL wires (matching push() calls exactly!):
# 0..16: fix17_1219
# U144_gates (len(U_195) - 14 gates)
# p1, p2, p3 (3 gates)
# pre_p_ops (grow to T93)
# [retire p1]
# 4 L7 gates (x&y, x&z, y&z, x&y&z)
# stream_events 'p' gates
A_all_1219 = list(fix17_1219)
for i in range(14, len(U_195)): A_all_1219.append(lift1219(U_195[i]))
A_all_1219 += [p1_1219, p2_1219, p3_1219]
for _, _, vp in pre_p_ops: A_all_1219.append(lift1219(vp))
A_all_1219 += [L7_1219[3], L7_1219[4], L7_1219[5], L7_1219[6]]
for ev in stream_events:
    if ev[0] == 'p': A_all_1219.append(lift1219(ev[3]))

B_A = span(A_all_1219)[0]
target_lin_30 = []
for j in range(30):
    v = lift1219(coeff_H_195[j])
    mL7 = pt7_to_L7((coeff_L >> (7 * j)) & 0x7f)
    for b in range(7):
        if (mL7 >> b) & 1: v ^= L7_1219[b]
    target_lin_30.append(v)

C_bcast = transpose([redx(B_A, v) for v in target_lin_30], len(A_all_1219))
W_q = fixed_q + list(range(46, 46 + peak_G - 17))
print(f"Emitting KMB: peak_G={peak_G}, qubits={max(W_q[1:])+1}, total_A={len(A_all_1219)}", flush=True)

def broadcast(p, u):
    for j in bits(u): O.append(cx(p, w_out[j]))

def mult(L_q, x, y, tgt, Z=0):
    a = one(x & ~1); assert a >= 1
    style = (y >> a) & 1
    v = y ^ (x if style else 0)
    b = one(v & ~1)
    assert b >= 1 and a != b
    Z0 = []
    for z, i in [(x, a), (v, b)]:
        for j in bits(z ^ (1 << i)): Z0.append(cx(L_q[j], L_q[i]))
    if style: Z0.append(cx(L_q[a], L_q[b]))
    if Z:
        Z0.extend(cx(tgt, w_out[i]) for i in bits(Z) if w_out[i] != tgt)
    O.extend(Z0); O.append(Op(49, (L_q[a], L_q[b], tgt))); O.extend(reversed(Z0))

def change(Y, W_loc, n):
    R = Y[:]; ops = []
    assert all(v == (1 << i) for i, v in enumerate(R[:n]))
    def row(i, j): R[j] ^= R[i]; ops.append(cx(W_loc[i], W_loc[j]))
    for i in range(n, len(Y)):
        if not ((R[i] >> i) & 1):
            row(next(j for j in range(i + 1, len(Y)) if (R[j] >> i) & 1), i)
        for j in range(n, len(Y)):
            if i != j and ((R[j] >> i) & 1): row(i, j)
    for i in range(n, len(Y)):
        for j in bits(R[i] ^ (1 << i)): O.append(cx(W_loc[j], W_loc[i]))
    O.extend(reversed(ops))

def retire(Y, R_vals, n, f_q):
    U_vals = [lin(R_vals, z) for z in Y]
    V_mat, sol = preparekill(U_vals, n)
    change([lin(Y, d) for d in V_mat], f_q, 47 if n == 47 and f_q != W_q else 17)
    for i, z in reversed(list(enumerate(sol))):
        O.append(Op(80, (f_q[n + i],), 0))
        for a, b in z: O.append(cz(f_q[a], f_q[b]))
    return U_vals[:n]

L_cur = list(fix17_1219)
for i in range(17): broadcast(W_q[i], C_bcast[i])
pos = 17
def push(x_mask, y_mask):
    global pos
    assert (lin(L_cur, x_mask) & lin(L_cur, y_mask)) == A_all_1219[pos], f"push mismatch at pos={pos}"
    mult(W_q, x_mask, y_mask, W_q[len(L_cur)])
    broadcast(W_q[len(L_cur)], C_bcast[pos])
    L_cur.append(A_all_1219[pos])
    pos += 1

# 1. Push U144_gates
for a, b, _ in U144_gates:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, lift1219(apply(U_195, a))), redx(BL_c, lift1219(apply(U_195, b))))

# 2. Push p1, p2, p3
if D.get('p1_fix14_mask') is not None:
    lin_p1_1219 = 0
    pm14 = D['p1_fix14_mask']
    for i in range(len(fix14_1219)):
        if (pm14 >> i) & 1: lin_p1_1219 ^= fix14_1219[i]
else:
    B_hi_1219 = [M1219, addresses[0], addresses[1], addresses[2], addresses[3], addresses[7]] + [word(BANK)[i]^word(BANK)[i-1] for i in range(6,35,7)]
    lin_p1_1219 = 0
    for i in range(len(B_hi_1219)):
        if (p1_mask >> i) & 1: lin_p1_1219 ^= B_hi_1219[i]
BL_c = span(L_cur)[0]; push(redx(BL_c, addresses[10]), redx(BL_c, lin_p1_1219))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[5]))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[6]))

# 3. Push pre_p_ops (grow to T93)
for vx, vy, vp in pre_p_ops:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))

# 4. Retire p1 (96 -> 95 wires)! Keep fix17 + L_H_nop1!
BL_c = span(L_cur)[0]
Y = [1 << i for i in range(17)]; kept_v = list(L_cur[:17]); BK = span(kept_v)[0]
for vh in L_H_nop1:
    v1219 = lift1219(vh)
    if red_r(BK, v1219)[0]:
        Y.append(redx(BL_c, v1219)); kept_v.append(v1219); BK = span(kept_v)[0]
n_keep = len(Y)
assert n_keep == len(L_cur) - 1, (n_keep, len(L_cur))
for i in range(len(L_cur)):
    if red_r(BK, L_cur[i])[0]:
        Y.append(1 << i); kept_v.append(L_cur[i]); BK = span(kept_v)[0]
L_cur = retire(Y, L_cur, n_keep, W_q)

# 5. Push 4 L7 gates (95 -> 99 wires = 128Q!)
for va, vb in [(x_1219, y_1219), (x_1219, z_1219), (y_1219, z_1219), (L7_1219[3], z_1219)]:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, va), redx(BL_c, vb))

# 6. Execute stream_events!
for ev in stream_events:
    if ev[0] == 'p':
        _, vx, vy, vp = ev
        BL_c = span(L_cur)[0]
        push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))
    elif ev[0] == 'm':
        _, gi = ev
        tm = gates[gi][2]
        BL_c = span(L_cur)[0]
        mult(W_q, redx(BL_c, u_mix[gi]), redx(BL_c, v_mix[gi]), w_out[one(tm)], tm)
    elif ev[0] == 'r':
        _, keep_g_list = ev
        BL_c = span(L_cur)[0]
        Y = [1 << i for i in range(17)]; kept_v = list(L_cur[:17]); BK = span(kept_v)[0]
        for cg in keep_g_list:
            v1219 = from_g_1219(cg)
            if red_r(BK, v1219)[0]:
                Y.append(redx(BL_c, v1219)); kept_v.append(v1219); BK = span(kept_v)[0]
        n_keep = len(Y)
        for i in range(len(L_cur)):
            if red_r(BK, L_cur[i])[0]:
                Y.append(1 << i); kept_v.append(L_cur[i]); BK = span(kept_v)[0]
        assert len(Y) == len(L_cur)
        L_cur = retire(Y, L_cur, n_keep, W_q)

# 7. Final retire (n = 47 using output wires, exact same as rebuild.py!)
V_fin = [v | (v << N1219) for v in L_cur]
final_out = [a | (b << N1219) for i, (a, b) in enumerate(zip(word(BANK), word(BANK - 1))) if i % 7 < 6]
R_fin = V_fin[:17] + final_out + V_fin[17:]
retire([1 << i for i in range(len(R_fin))], R_fin, 47, W_q[:17] + w_out + W_q[17:len(L_cur)])
O.extend(tags_ops)
t_kmb.ops = O
hdr = list(t_kmb.header); hdr[1] = max(W_q[1:]) + 1; t_kmb.header = tuple(hdr)
raw = t_kmb.to_bytes()
r_chk = NativeKMB.parse(raw)
assert r_chk.to_bytes() == raw
check_kmb(BANK, r_chk)
OUT_KMB.write_bytes(raw)
print(f"=== SUCCESS!! BANK {BANK} VERIFIED 100% (BOTH DIRECTIONS + ALL HMR PHASES)!! ===", flush=True)
print(f"File: {OUT_KMB}", flush=True)
print("Stats:", r_chk.stats(), flush=True)
