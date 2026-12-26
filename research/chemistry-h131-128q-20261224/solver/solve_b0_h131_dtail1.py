"""BANK 0 H131 d_tail=1 PERFECT SOLVER (224.750 PAID @ 128Q => TOTAL 3,068.750 PAID @ 128Q!!):
  - Exact stream width theorem: 2*MIN_M0 + n_partial + d_tail - n_protect >= 69
    With MIN_M0=34, n_partial=1, d_tail=1 (30-gate dep D_gs in G/(F1219+[p2])), n_protect=1 ([p2] => 0.750p):
      2*34 + 1 + 1 - 1 = 69 >= 69 => LG_plateau = 92 => peak_G = 94 <= 94 GUARANTEED at N_RESTORE=4!!
  - init.json ALREADY has |D_gs|=30, len(U_ch)=15 (v0), v1_res & v2_res aw=0 in |T_ch|=35,
    DROP=1 F34+partial => rk(U_ch + F34 + partial + [v1_res, v2_res]) = 85 => u_at_88 = 21 at m=40!!
  - 20% of T0s hit v3 (+aw<=3 => |tail|<=38) + v4..v8 (aw=0 => ALL 9 links v0..v8 in U_66, ZERO outside links!!)
  - Pure twins_p1 => |K|=69, |R|=69, |J|=2, L_H=71/91 (Stage 3A solves in ~5 min!)
  - terminal7 with protect=[p2] => start=91/93, flags=[2,3] (0.750p) => Bank 0 = 224.750p @ 128Q!!
"""
import json, sys, os, time, random, subprocess, shutil, itertools
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

SCR = Path(r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch")
PEER = Path(r"C:\Users\81808\.openclaw\gvqcc\research\peer_3078p875_h133")
PEER_SOLVER = PEER / "solver"
PEER_B0 = PEER / "bank0"
os.environ["ANGLE_PARENT"] = r"C:\Users\81808\.openclaw\gvqcc\research\candidate_3078p875_base"
sys.path.insert(0, str(SCR / "b0_h131_depfg_r4"))
sys.path.insert(0, str(PEER_SOLVER))
sys.path.insert(0, str(PEER_B0))
from inner import *
from rebuild import addresses
import core, rise, best, opt, terminal7

N_RESTORE = 4
T_TARGET = 91; T0_TARGET = 88; MIN_M0 = 34; PARTIAL_IDX = 34; N_TAIL_KEEP = 38
WORK = SCR / "b0_h131_dtail1_r4"
WORK.mkdir(exist_ok=True)
t0 = time.time()
def log(*a): print(f"[B0-DTAIL1-r4(224.75p) {time.time()-t0:6.1f}s]", *a, flush=True)

orig = json.loads((SCR / "h133_seeds/candidate_0_H131.json").read_text())
orig_hu_f8 = orig['hu_f8']; orig_hv_f8 = orig['hv_f8']; coeff_H_f8 = orig['coeff_H_f8']
rows = [{int(k): int(v) for k, v in r.items()} for r in orig['rows']]
nr, n_f8, n_s4, dimH = orig['nr'], orig['n_f8'], orig['n_s4'], orig['dimH']
assert (nr, n_f8, n_s4, dimH) == (227, 128, 0, 131)
F_f8 = (1 << n_f8) - 1; N = 1219; MALL = (1 << N) - 1

wk = getwords(0); data30 = [wk[i] for i in range(35) if i % 7 < 6]
a_bits = [sum(((a >> b) & 1) << a for a in range(N)) for b in range(11)]
recipes = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]
tags = [a_bits[i] & a_bits[j] for i, j in recipes]
def to_rows(v1219, m): return sum((((v1219 >> rows[r][0]) & 1) << r) for r in range(m))
def lift(v):
    out = 0
    for r in ids(v):
        for a in rows[r].values(): out |= (1 << a)
    return out

p1_1219 = a_bits[10]; p2_1219 = p1_1219 & a_bits[5]; p3_1219 = p1_1219 & a_bits[6]
p1_nr, p2_nr, p3_nr = [to_rows(v, nr) for v in (p1_1219, p2_1219, p3_1219)]
fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
fix14_nr = [to_rows(v, nr) for v in fix14_1219]
fix13_idx = [i for i in range(14) if i != 8]
fix13_f8 = [to_rows(fix14_1219[i], n_f8) for i in fix13_idx]
lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]
coeff_L = orig['coeff_L']; orig_gates = orig['gates']
def ws(v): return ' '.join('%x' % ((v >> (i * 64)) & ((1 << 64) - 1)) for i in range(4))

init_d = json.loads((WORK / "init.json").read_text())
perm = init_d['perm']; U_ch = init_d['U_ch']; G_ch = init_d['G_ch']; V_ch = init_d['V_ch']
v1_res = init_d['v1_res']; v2_res = init_d['v2_res']; T_ch = init_d['T_ch']; D_gs = init_d['D_gs']; pg_side = init_d['pg_side']
gates = [orig_gates[i] for i in perm]
hu_f8 = [orig_hu_f8[i] for i in perm]; hv_f8 = [orig_hv_f8[i] for i in perm]
tms = [t for _, _, t in gates]
first_gates = list(range(MIN_M0))
rem_mid_pool = [g for g in range(PARTIAL_IDX + 1, 94) if g not in set(T_ch)]
pg_ctrl_f8 = hu_f8[PARTIAL_IDX] if pg_side == 0 else hv_f8[PARTIAL_IDX]
E_lo1 = [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if (t >> j & 1) and (pv & 1)) for j in range(30)]
fix17_f = fix13_f8 + [1 << 128, 1 << 131, (1 << 132) | (1 << 129), (1 << 133) | (1 << 130)]
fix18_p2 = fix17_f + [1 << 129]
um_r = [hu_f8[i] | (pt2L7(p) << 131) for i, (p, q, t) in enumerate(gates)]
vm_r = [hv_f8[i] | (pt2L7(q) << 131) for i, (p, q, t) in enumerate(gates)]
F_v = [v1_res, v2_res] + [hu_f8[i] for i in first_gates] + [hv_f8[i] for i in first_gates] + [pg_ctrl_f8]
assert rank(U_ch + F_v) == 85, f"Expected rk=85, got {rank(U_ch + F_v)}"

def intersect_f8(S1, S2): return orth(orth(S1, n_f8) + orth(S2, n_f8), n_f8)
def proj_f8(gs):
    vecs = list(fix18_p2) + [v for g in gs for v in (um_r[g], vm_r[g])]
    Bhi = {}; out = []
    for v in vecs:
        r, cm = red(Bhi, v >> 128, v, add=True)
        if r == 0: out.append(cm)
    return [v for v, _ in bs(out).values()]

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
    x0 = sum((1 << (c - 1)) for c, (_, y) in rref.items() if y)
    piv_set = {c - 1 for c in rref.keys()}
    nulls = []
    for fv in range(n_vars):
        if fv in piv_set: continue
        v = 1 << fv
        for c, (r, _) in rref.items():
            if (r >> fv) & 1: v |= (1 << (c - 1))
        nulls.append(v)
    return x0, nulls

def call_target_step(U_vecs, P_checks, Q_checks, n_bits, max_trials=5000000, seed=42, pair=False):
    d = len(U_vecs); m = len(P_checks)
    piP_loc = [sum((((p >> b) & 1) << pi) for pi, p in enumerate(P_checks)) for b in range(n_bits)]
    piQ_loc = [sum((((qc >> b) & 1) << qi) for qi, qc in enumerate(Q_checks)) for b in range(n_bits)]
    M64 = (1 << 64) - 1
    lines = [f"{d} {m} {max_trials} {seed:x}"]
    for i in range(d):
        lines.append(" ".join(f"{apply(piP_loc, U_vecs[i] & U_vecs[j]) & M64:x} {apply(piP_loc, U_vecs[i] & U_vecs[j]) >> 64:x}" for j in range(d)))
    for i in range(d):
        lines.append(" ".join(f"{apply(piQ_loc, U_vecs[i] & U_vecs[j]):x}" for j in range(d)))
    exe = SCR / ("collision.exe" if pair else ("boot_avx2.exe" if (d <= 58 and m <= 64) else "target_step_omp.exe"))
    p = subprocess.run([str(exe)], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    toks = p.stdout.decode().strip().split()
    if len(toks) < 4: return None
    if pair: return tuple(int(x, 16) for x in toks)
    return (int(toks[0], 16) | (int(toks[1], 16) << 64)), (int(toks[2], 16) | (int(toks[3], 16) << 64))

# Precompute Q(fix13 + [v0, v1_res, v2_res]) and base3 for instant v3..v8 check at U_21!
C3_pre = fix13_f8 + V_ch + [v1_res, v2_res]; Bc3_pre = bs(C3_pre)
Q3_pre = [C3_pre[i] & C3_pre[j] for i in range(len(C3_pre)) for j in range(i) if add(Bc3_pre, C3_pre[i] & C3_pre[j])[0]]
base3_pre = list(fix18_p2) + V_ch + [v1_res, v2_res] + [v for g in T_ch for v in (um_r[g], vm_r[g])]
B_b3_pre = bs(base3_pre)
need3 = 38 - len(T_ch)

def check_v3_to_v8(P_chk, U_cur):
    piP_c = [sum((((p >> b) & 1) << i) for i, p in enumerate(P_chk)) for b in range(n_f8)]
    Bp = {}; in_T0 = []; Bf = bs(U_cur + E_lo1 + [v1_res, v2_res])
    for v in Q3_pre:
        r, cm = red(Bp, apply(piP_c, v), v, add=True)
        if r == 0 and red(Bf, cm)[0]: in_T0.append(cm)
    B_bi = dict(B_b3_pre); B_bi_rep = {kb: (vb, 0) for kb, (vb, _) in B_b3_pre.items()}
    in_map = []; hit3 = None
    for vq in in_T0:
        if red(B_bi, vq)[0]: add(B_bi, vq); add(B_bi_rep, vq, 1 << len(in_map)); in_map.append(vq)
        elif red(Bf, vq)[0]: hit3 = (0, vq, []); break
    if not hit3:
        piv_desc = sorted(B_bi_rep.keys(), reverse=True)
        def enc_rem(vec):
            val = vec; rep = 0
            for pi in piv_desc:
                if (val >> pi) & 1: vb, mb = B_bi_rep[pi]; val ^= vb; rep ^= mb
            return val, rep
        g_opts = []
        for gi_o, g in enumerate(rem_mid_pool):
            ru, repu = enc_rem(um_r[g]); rv, repv = enc_rem(vm_r[g])
            g_opts.append([(ru, repu, gi_o), (rv, repv, gi_o), (ru ^ rv, repu ^ repv, gi_o)])
        syn1 = {}
        for gi_o, opts_g in enumerate(g_opts):
            for syn, rep, _ in opts_g:
                if syn == 0 and rep and red(Bf, apply(in_map, rep))[0]:
                    hit3 = (1, apply(in_map, rep), [rem_mid_pool[gi_o]]); break
                if need3 >= 2 and syn in syn1:
                    r0, g0 = syn1[syn]
                    if g0 != gi_o and (rep ^ r0) and red(Bf, apply(in_map, rep ^ r0))[0]:
                        hit3 = (2, apply(in_map, rep ^ r0), [rem_mid_pool[g0], rem_mid_pool[gi_o]])
                else: syn1[syn] = (rep, gi_o)
            if hit3 and hit3[0] <= 2: break
        if not hit3 and need3 >= 3:
            for i1 in range(len(rem_mid_pool)):
                for s1, r1, _ in g_opts[i1]:
                    for i2 in range(i1 + 1, len(rem_mid_pool)):
                        for s2, r2, _ in g_opts[i2]:
                            ts = s1 ^ s2
                            if ts in syn1:
                                r3, i3 = syn1[ts]
                                if i3 != i1 and i3 != i2 and (r1 ^ r2 ^ r3) and red(Bf, apply(in_map, r1 ^ r2 ^ r3))[0]:
                                    hit3 = (3, apply(in_map, r1 ^ r2 ^ r3), [rem_mid_pool[i1], rem_mid_pool[i2], rem_mid_pool[i3]]); break
                        if hit3: break
                if hit3: break
    if not hit3: return None
    aw3, v3_vec, gs3 = hit3
    tl3 = sorted(set(T_ch) | set(gs3))
    pad_ex = [g for g in rem_mid_pool if g not in set(tl3)]
    tl38 = sorted(tl3 + pad_ex[:38 - len(tl3)])
    Bt38 = proj_f8(tl38)
    T0_space = orth(P_chk, n_f8)
    T0_Bt = intersect_f8(T0_space, Bt38)
    C = list(C3_pre) + [v3_vec]; lks = [v1_res, v2_res, v3_vec]
    for st in range(4, 9):
        Bc = bs(C)
        Qs = [C[i] & C[j] for i in range(len(C)) for j in range(i) if add(Bc, C[i] & C[j])[0]]
        Is = intersect_f8(C + Qs, T0_Bt)
        vc = [vv for vv in Is if red(bs(U_cur + E_lo1 + lks), vv)[0]]
        if not vc: return None
        C.append(vc[0]); lks.append(vc[0])
    return lks, tl38  # lks = [v1, v2, v3, v4, v5, v6, v7, v8] ALL inside T0 cap B_tail38!!

# ============ STEP 2: COMPACT U_15 -> U_21 -> U_58 WITH INSTANT 9-LINK CHECK! ============
pair_file = WORK / "pair.json"
if pair_file.exists():
    U_cp, G_cp, P_cp, links_8, tail38 = json.loads(pair_file.read_text())
else:
    log(f"STEP 2: compact U_15 -> U_21 -> U_58 with 20%-hit 9-link d_tail=1 check (rk=85 -> T0=88, m=40, u_at_88=21)...")
    rng_c = random.Random(20261224 + 5511)
    U_cp = None; n_u21 = 0; n_gold = 0
    for outer in range(2000):
        U19 = list(U_ch); G19 = list(G_ch); ok19 = True
        while rank(U19 + F_v) < 87:
            P19 = orth(U19 + F_v, n_f8)
            res = call_target_step(U19, P19, orth(U19 + E_lo1 + [v1_res, v2_res], n_f8)[:60], n_f8, 25000000, rng_c.getrandbits(48), True)
            if not res: ok19 = False; break
            a, b, c, dd = res
            for x, y in [(a, b), (c, dd)]:
                p = apply(U19, x) & apply(U19, y)
                if rank(U19 + E_lo1 + [v1_res, v2_res, p]) != len(U19) + 33: ok19 = False; break
                U19.append(p); G19.append((x, y, p))
            if not ok19: break
        if not ok19 or rank(U19 + F_v) != 87: continue
        P19 = orth(U19 + F_v, n_f8); Q19 = orth(U19 + E_lo1 + [v1_res, v2_res], n_f8)[:60]
        for br in range(8):
            res = call_target_step(U19, P19, Q19, n_f8, 25000000, rng_c.getrandbits(48), True)
            if not res: continue
            U = list(U19); G = list(G19); ok21 = True
            a, b, c, dd = res
            for x, y in [(a, b), (c, dd)]:
                p = apply(U, x) & apply(U, y)
                if rank(U + E_lo1 + [v1_res, v2_res, p]) != len(U) + 33: ok21 = False; break
                U.append(p); G.append((x, y, p))
            if not ok21 or rank(U + F_v) != 88: continue
            n_u21 += 1
            P = orth(U + F_v, n_f8)
            chk = check_v3_to_v8(P, U)
            if chk is None: continue
            lks8, tl38 = chk
            n_gold += 1
            log(f"  GOLDEN #{n_gold} at n_u21={n_u21}: ALL 9 LINKS IN |tail|={len(tl38)} + d_tail=1 -> growing U_21 -> U_58!")
            # Grow U_21 -> U_58 keeping independence from E_lo1 + lks8 (58 + 30 + 8 = 96 <= 128!!)!
            seen_p1 = set(); hit1s = []
            Q21 = orth(U + E_lo1 + lks8, n_f8)[:60]
            for _ in range(16):
                h1 = call_target_step(U, P, Q21, n_f8, 15000000, rng_c.getrandbits(48), False)
                if not h1: continue
                p1 = apply(U, h1[0]) & apply(U, h1[1])
                if p1 not in seen_p1: seen_p1.add(p1); hit1s.append((h1[0], h1[1], p1))
                if len(hit1s) >= 4: break
            for a1, b1, p1 in hit1s:
                U22 = U + [p1]; G22 = G + [(a1, b1, p1)]
                Q22 = orth(U22 + E_lo1 + lks8, n_f8)[:60]
                seen_p2 = set(); hit2s = []
                for _ in range(10):
                    h2 = call_target_step(U22, P, Q22, n_f8, 25000000, rng_c.getrandbits(48), False)
                    if not h2: continue
                    p2 = apply(U22, h2[0]) & apply(U22, h2[1])
                    if p2 not in seen_p2: seen_p2.add(p2); hit2s.append((h2[0], h2[1], p2))
                    if len(hit2s) >= 2: break
                for a2, b2, p2 in hit2s:
                    Ug = U22 + [p2]; Gg = G22 + [(a2, b2, p2)]; ok_g = True
                    while len(Ug) < 58:
                        mt = 25000000 if len(Ug) <= 24 else max(300000, 1 << max(0, 51 - len(Ug)))
                        res_g = None
                        for _ in range(8 if len(Ug) <= 24 else 3):
                            res_g = call_target_step(Ug, P, orth(Ug + E_lo1 + lks8, n_f8)[:60], n_f8, mt, rng_c.getrandbits(48), False)
                            if res_g: break
                        if not res_g: ok_g = False; break
                        pg = apply(Ug, res_g[0]) & apply(Ug, res_g[1]); Ug.append(pg); Gg.append((res_g[0], res_g[1], pg))
                    if ok_g and len(Ug) == 58:
                        U_cp, G_cp, P_cp, links_8, tail38 = Ug, Gg, P, lks8, tl38
                        pair_file.write_text(json.dumps([U_cp, G_cp, P_cp, links_8, tail38]))
                        log(f"STEP 2 DONE: GOLDEN U_58 + ALL 9 LINKS + d_tail=1 (n_u21={n_u21}, n_gold={n_gold})!!")
                        break
                if U_cp is not None: break
            if U_cp is not None: break
        if U_cp is not None: break
    assert U_cp is not None

# ============ STEP 3: ABSORB ALL 8 LINKS INTO U_66 + LIFT TO 227 + fit_z0 ============
new_file = WORK / "new.json"
if new_file.exists():
    D_new = json.loads(new_file.read_text())
else:
    log("STEP 3: ZERO-OUTSIDE-LINK ABSORPTION (all 8 links v1..v8 absorbed into U_66 via cover.exe + cover_160)...")
    M64 = (1 << 64) - 1
    def cover_single_target(U_list, v_target, seed):
        T1 = U_list + [v_target]
        for off in range(16):
            inp = f"128 {len(U_list)} {len(T1)} {len(U_list)} {seed + off * 97}\n" + "\n".join(map(ws, U_list + T1 + U_list)) + "\n"
            p = subprocess.run([str(SCR / "cover.exe")], input=inp, text=True, capture_output=True)
            if p.returncode == 0:
                r = [int(t, 16) for t in p.stdout.split()]
                av = sum(w << (64 * i) for i, w in enumerate(r[:4]))
                bv = sum(w << (64 * i) for i, w in enumerate(r[4:]))
                BL = bs(U_list)
                ra, am = red(BL, av); rb, bm = red(BL, bv)
                pv = av & bv
                assert ra == 0 and rb == 0 and red(BL, pv)[0] and not red(bs(T1), pv)[0]
                return am, bm, pv
        return None

    _col_grp = {}
    for _ri, _row in enumerate(rows):
        if _ri < n_f8: continue
        _col_grp.setdefault(next(iter(_row.values())) & ~0x70, []).append(_ri)
    _grp_reps = [_s[0] for _s in _col_grp.values()]
    _idx160 = list(range(n_f8)) + _grp_reps
    def to160(v_nr): return sum((((v_nr >> _r) & 1) << _i) for _i, _r in enumerate(_idx160))
    def cover_single_target_160(U_nr_list, v_nr_target, seed):
        U160 = [to160(u) for u in U_nr_list]; vt160 = to160(v_nr_target)
        T160 = U160 + [vt160]; BL160 = bs(U160)
        assert red(BL160, vt160)[0] != 0
        for off in range(20):
            inp = f"160 {len(U160)} {len(T160)} {len(U160)} {seed + off * 97}\n" + "\n".join(map(ws, U160 + T160 + U160)) + "\n"
            p = subprocess.run([str(SCR / "cover.exe")], input=inp, text=True, capture_output=True)
            if p.returncode == 0:
                r = [int(t, 16) for t in p.stdout.split()]
                av = sum(w << (64 * i) for i, w in enumerate(r[:4]))
                bv = sum(w << (64 * i) for i, w in enumerate(r[4:]))
                ra, am = red(BL160, av); rb, bm = red(BL160, bv)
                assert ra == 0 and rb == 0
                p_nr = apply(U_nr_list, am) & apply(U_nr_list, bm)
                assert red(bs(U_nr_list), p_nr)[0] and not red(bs(U_nr_list + [v_nr_target]), p_nr)[0]
                return am, bm, p_nr
        return None

    def eval_vec(x):
        hu_e = sum(((q & x).bit_count() & 1) << i for i, q in enumerate(hu_f8))
        hv_e = sum(((q & x).bit_count() & 1) << i for i, q in enumerate(hv_f8))
        cH_e = sum(((q & x).bit_count() & 1) << i for i, q in enumerate(coeff_H_f8))
        return hu_e, hv_e, cH_e
    def call_solve_s2(U_free, hv_K, cH_K, x0, tgt0):
        hu0, hv0, cH0 = eval_vec(x0)
        U_eval = [eval_vec(u) for u in U_free]
        lines = [f"{len(U_free)} {len(hv_K)} {1<<24} 1",
                 f"{tgt0:x} {hu0 & M64:x} {hu0 >> 64:x} {hv0 & M64:x} {hv0 >> 64:x} {cH0:x}",
                 " ".join(f"{t:x}" for t in tms)]
        for hu, hv, cH in U_eval: lines.append(f"{hu & M64:x} {hu >> 64:x} {hv & M64:x} {hv >> 64:x} {cH:x}")
        for hv, cH in zip(hv_K, cH_K): lines.append(f"{hv & M64:x} {hv >> 64:x} {cH:x}")
        p = subprocess.run([str(SCR / "s94.exe")], input=("\n".join(lines) + "\n").encode(), capture_output=True)
        if p.returncode != 0: return None
        out_l = p.stdout.decode().strip().splitlines()
        if not out_l: return None
        m_hex, cm_hex = out_l[0].split()[:2]
        return int(m_hex, 16), int(cm_hex, 16)

    # Absorb links_8 into U_cp (58 -> 66) in f8 first to verify!
    LL_f8 = list(U_cp); GG_f8 = list(G_cp)
    for li, vl in enumerate(links_8):
        res = cover_single_target(LL_f8, vl, 50505 + li * 131)
        assert res is not None, f"cover f8 failed on link {li}"
        am, bm, pv = res; GG_f8.append((am, bm, pv)); LL_f8.append(pv)
    assert len(LL_f8) == 66 and rank(LL_f8 + E_lo1) == 96

    order = list(range(n_f8, nr))
    D_new = None
    for trial in range(60):
        def map_mask(m_f8):
            out = 0
            for b in ids(m_f8): out |= 1 << (fix13_idx[b] if b < 13 else b + 1)
            return out
        rng_p1 = random.Random(999111 + trial * 101)
        U_nr = list(fix14_nr); G_nr = []
        n_ch_g = len(G_ch); n_cp_g = len(G_cp)
        for am, bm, pv in GG_f8[:n_ch_g]:
            am2, bm2 = map_mask(am), map_mask(bm)
            p_nr = apply(U_nr, am2) & apply(U_nr, bm2)
            assert (p_nr & F_f8) == pv
            G_nr.append((am2, bm2, p_nr)); U_nr.append(p_nr)
        B_uch_f8 = {}
        for j in range(len(U_nr)):
            if j == 8: continue
            add(B_uch_f8, U_nr[j] & F_f8, 1 << j)
        V_ch_nr = []
        for vc in V_ch:
            rc, mc = red(B_uch_f8, vc); assert rc == 0
            V_ch_nr.append(apply(U_nr, mc))
        for am, bm, pv in GG_f8[n_ch_g:n_cp_g]:
            am2, bm2 = map_mask(am), map_mask(bm)
            if rng_p1.getrandbits(1): am2 ^= (1 << 8)
            if rng_p1.getrandbits(1): bm2 ^= (1 << 8)
            p_nr = apply(U_nr, am2) & apply(U_nr, bm2)
            assert (p_nr & F_f8) == pv
            G_nr.append((am2, bm2, p_nr)); U_nr.append(p_nr)
        fix13_nr = [fix14_nr[i] for i in fix13_idx]
        C_f8 = list(fix13_f8) + list(V_ch); C_nr = list(fix13_nr) + list(V_ch_nr)
        links_nr = []; ok_lk = True
        for li, v_lk_f8 in enumerate(links_8):
            B_q = {}
            for ii in range(len(C_f8)):
                for jj in range(ii + 1): add(B_q, C_f8[ii] & C_f8[jj], C_nr[ii] & C_nr[jj])
            rq, v_lk_nr = red(B_q, v_lk_f8)
            assert rq == 0 and (v_lk_nr & F_f8) == v_lk_f8
            res160 = cover_single_target_160(U_nr, v_lk_nr, 888001 + trial * 131 + li * 37)
            if res160 is None: ok_lk = False; break
            am_nr, bm_nr, p_nr = res160
            G_nr.append((am_nr, bm_nr, p_nr)); U_nr.append(p_nr)
            C_f8.append(v_lk_f8); C_nr.append(v_lk_nr); links_nr.append(v_lk_nr)
        if not ok_lk: continue
        U_nop1 = [U_nr[i] for i in range(len(U_nr)) if i != 8]
        X = [u & F_f8 for u in U_nop1]
        if rank(X + E_lo1) != 96: continue
        kk = orth(X + hu_f8, n_f8)
        hvk = [eval_vec(e) for e in kk]
        assert all(not a for a, b, c in hvk)
        hv_k = [b for a, b, c in hvk]; ch_k = [c for a, b, c in hvk]
        point = {}; ok_s2 = True
        for n_i, r in enumerate(order):
            row = rows[r]; a0 = row[0]
            A = X.copy(); b = [(w >> r) & 1 for w in U_nop1]
            if len(row) == 2:
                A += E_lo1
                b.extend(((w >> a0) ^ (w >> row[1]) ^ (coeff_L >> (7 * j))) & 1 for j, w in enumerate(data30))
            x, free = solve_gf2(A, b, n_f8)
            assert x is not None
            tmp = bs(kk); uf = [a for a in free if add(tmp, a)[0]]
            target = sum(((w >> a0) & 1) << j for j, w in enumerate(data30))
            res = call_solve_s2(uf, hv_k, ch_k, x, target)
            if res is None:
                log(f"  S2 miss trial={trial} row_idx={n_i} r={r}")
                order.remove(r); order.insert(0, r); ok_s2 = False; break
            a_m, b_m = res
            point[r] = x ^ apply(uf, a_m) ^ apply(kk, b_m)
        if not ok_s2: continue
        def extend(zv): return zv + sum(((zv & t).bit_count() % 2) << i for i, t in point.items())
        for w in U_nop1: assert w == extend(w & F_f8)
        allH = [extend(1 << i) for i in range(n_f8)] + [p1_nr, p2_nr, p3_nr]
        hu = list(map(extend, hu_f8)); hv = list(map(extend, hv_f8)); co = list(map(extend, coeff_H_f8))
        low = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
        mix = [(lift(u) ^ low[p]) & (lift(vv) ^ low[q]) for u, vv, (p, q, t) in zip(hu, hv, gates)]
        for j, w in enumerate(data30):
            got = lift(co[j]) ^ low[(coeff_L >> (7 * j)) & 127] ^ XX(mix[i] for i, t in enumerate(tms) if t >> j & 1)
            assert got == w
        vchain_all = [extend(v) for v in (V_ch + links_8)]
        pg_ctrl_nr = hu[PARTIAL_IDX] if pg_side == 0 else hv[PARTIAL_IDX]
        D_new = dict(
            bank=0, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH, gates=gates, coeff_L=coeff_L,
            hu_199=hu, hv_199=hv, coeff_H_199=co, H_199=allH, U81_199=U_nr, U144_gates=G_nr,
            p1_199=p1_nr, p2_199=p2_nr, p3_199=p3_nr, fix14_199=fix14_nr,
            first_gates=first_gates, min_m0=MIN_M0, p1_mask=0, p1_fix14_mask=0, p1_is_a10=True,
            n_tail_keep=N_TAIL_KEEP, n_restore=N_RESTORE, keep_p1=True, protect=[p2_1219],
            vchain=vchain_all, tail=tail38, partial_controls=[pg_ctrl_nr], trial=trial
        )
        new_file.write_text(json.dumps(D_new))
        log(f"*** STEP 3 DONE: ALL 30 OUTPUTS VERIFIED on trial={trial} (len(U_nr)={len(U_nr)}, |tail|={len(tail38)}, 9 links!!) ***")
        break
    assert D_new is not None

def verify_stream_peak(s):
    H_b = []; BH = {}
    for v in s['H_199']:
        if red(BH, v)[0]: add(BH, v, 1 << len(H_b)); H_b.append(v)
    x = addresses[4]; y = addresses[5] ^ p2_1219; z = addresses[6] ^ p3_1219
    L7 = [x, y, z, x & y, x & z, y & z, x & y & z]
    BG = {}
    for idx, v in enumerate([lift(vh) for vh in H_b] + L7): add(BG, v, 1 << idx)
    def to_g(v1219): r, c = red(BG, v1219); assert r == 0; return c
    def intersect_g(S1, S2): return orth(orth(S1, dimH + 7) + orth(S2, dimH + 7), dimH + 7)
    def complete(X, Y):
        B = bs(X); return X + [t for t in Y if add(B, t)[0]]
    fix14 = [lift(v) for v in s['fix14_199']]
    fix17 = fix14 + [addresses[4], addresses[5], addresses[6]]
    fix17_g = [to_g(v) for v in fix17]; fix12_g = fix17_g[:9] + fix17_g[14:]; tag_g = fix17_g[9:14]
    L7g = [to_g(v) for v in L7]; p1g, p2g, p3g = to_g(p1_1219), to_g(p2_1219), to_g(p3_1219)
    low_loc = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
    um_g = [to_g(lift(s['hu_199'][i]) ^ low_loc[s['gates'][i][0]]) for i in range(94)]
    vm_g = [to_g(lift(s['hv_199'][i]) ^ low_loc[s['gates'][i][1]]) for i in range(94)]
    controls = lambda gs: [w for i in gs for w in (um_g[i], vm_g[i])]
    L_H = list(s['U81_199']) + [s['p2_199'], s['p3_199']]
    for i in s['first_gates']:
        for v in (s['hu_199'][i], s['hv_199'][i]):
            if red(bs(L_H), v)[0]: L_H.append(v)
    for v in s.get('partial_controls', []):
        if red(bs(L_H), v)[0]: L_H.append(v)
    cut = 94 - s['n_tail_keep']; ord_f = s['ord_full']
    hi0 = fix12_g + [to_g(lift(v)) for v in L_H]
    K = fix12_g + [p1g, p2g, p3g]
    need0 = K + L7g[3:] + controls(ord_f[:cut])
    shared = intersect_g(hi0, need0)
    base = complete(fix12_g, K + shared)
    rec_idx = None
    for ri in itertools.combinations(range(5), s['n_restore']):
        gn = [tag_g[i] for i in ri]
        if len(bs(base + gn)) == len(base) + len(gn): rec_idx = ri; gone = gn; break
    if rec_idx is None: return False, "no_tag_comp"
    keep = complete(base + gone, hi0); keep = base + keep[len(base) + len(gone):]
    LG = keep + L7g[3:]
    if len(LG) > 94: return False, f"first_cut={len(LG)}"
    prot_g = [to_g(w) for w in s['protect']]; ntk = s['n_tail_keep']
    def do_ret(L, rl):
        if len(rl) < ntk: return L
        nd = list(fix17_g) + prot_g + controls(rl)
        nL = complete(fix12_g, intersect_g(L, nd))
        while len(rl) > ntk and len(nL) < min(92, len(L)):
            nL.append(next(w for w in L if red(bs(nL), w)[0]))
        return nL
    LG = do_ret(LG, ord_f[s['min_m0']:])
    BH_a = bs(L_H)
    for ik in range(s['min_m0'], cut):
        gi = ord_f[ik]
        BL = bs(LG); ag = [v for v in (um_g[gi], vm_g[gi]) if add(BL, v)[0]]
        if len(LG) + len(ag) > 94: return False, f"peak>94 at ik={ik} ({len(LG)}+{len(ag)})"
        add(BH_a, s['hu_199'][gi]); add(BH_a, s['hv_199'][gi])
        LG = do_ret(LG + ag, ord_f[ik + 1:])
    if len(BH_a) != dimH: return False, f"A_H={len(BH_a)}!={dimH}"
    if len(LG) + len(gone) > 94: return False, f"cut_restore={len(LG)+len(gone)}"
    return True, f"PASS(first={len(keep)+4}, end_mid={len(LG)}, cut_tot={len(LG)+len(gone)})"

# ============ STEP 4+5+6 (|K|=69, |R|=69, |J|=2, L_H=71/91, peak_G<=94!!) ============
boost_file = WORK / "boost.json"
rows_cache = WORK / "boost.rows"
twins_cache = WORK / "twins.json"
retail_file = WORK / "retail.json"
final_file = WORK / "final.json"
pairs_file = WORK / "stage3.pairs"

def build_boost_and_retail(boost_try):
    log(f"STEP 4 (try={boost_try}): s2all + pure twins_p1 (|K|=69, |R|=69, L_H=71/91)...")
    d = json.loads(new_file.read_text())
    G = d['gates']; h = d['H_199']; u = d['hu_199']; v = d['hv_199']; z = d['coeff_H_199']
    U14 = d['U81_199']; U_nop1 = [U14[i] for i in range(len(U14)) if i != 8]
    S = U_nop1
    E = [XX(v0 for v0, (a, b, t) in zip(u, G) if (b & 1) and (t >> i & 1)) for i in range(30)]
    Y = orth([q & F_f8 for q in S + E], n_f8); X = orth([q & F_f8 for q in S], n_f8)
    assert len(Y) == 32
    xold = {r: sum((h[i] >> r & 1) << i for i in range(n_f8)) for r in range(n_f8, nr)}
    T = U_nop1 + [w for i in d['first_gates'] for w in (u[i], v[i])] + list(d.get('partial_controls', []))
    M64 = (1 << 64) - 1
    def ev_s2(t):
        a, b, c = [sum(((q & t).bit_count() % 2) << i for i, q in enumerate(V)) for V in [u, v, z]]
        return f'{a & M64:x} {a >> 64:x} {b & M64:x} {b >> 64:x} {c:x}'
    Z_str = ' '.join(f'{t:x}' for t in tms)
    if rows_cache.exists():
        sel = {int(a): b for a, b in json.loads(rows_cache.read_text()).items()}
    else:
        sel = {}
        for r in range(n_f8, nr):
            B_loc = Y if len(rows[r]) == 2 else X
            x = xold[r]
            t_rhs = sum(((m >> r) & 1) << j for j, m in enumerate(z)) ^ XX(t for a, b, t in zip(u, v, tms) if (a & b) >> r & 1)
            fields = [f'{len(B_loc)} 0 1 1', f'{t_rhs:x} {ev_s2(x)}', Z_str, *map(ev_s2, B_loc)]
            q = subprocess.run([str(SCR / "s2all.exe")], input='\n'.join(fields) + '\n', capture_output=True, text=True, check=True)
            ans = [x ^ apply(B_loc, int(row.split()[0], 16)) for row in q.stdout.splitlines()]
            assert x in ans; sel[r] = ans
        rows_cache.write_text(json.dumps(sel))
    tot_m = sum(map(len, sel.values()))
    def fmt4(x): return f"{x & M64:x} {(x>>64)&M64:x} {(x>>128)&M64:x} {(x>>192)&M64:x}"
    def get4(toks): return sum(int(t, 16) << (64 * i) for i, t in enumerate(toks))
    P_vec = [d['p1_199'], d['p2_199'], d['p3_199']]
    rows_ord = sorted(sel, key=lambda r: (len(sel[r]), r))
    if twins_cache.exists():
        extra = [tuple(x) for x in json.loads(twins_cache.read_text())]
        fk = len(extra)
    else:
        mpop = max(140, int(tot_m * 0.40))
        p_tw = None
        for off in range(6):
            tw_lines = [f"{n_f8} {len(U_nop1)} {len(T)} {len(rows_ord)} 400000 3 {8888821 + boost_try * 10007 + off * 97}"]
            for x in U_nop1: tw_lines.append(fmt4(x))
            for x in T: tw_lines.append(fmt4(x))
            for x in P_vec: tw_lines.append(fmt4(x))
            for r in rows_ord:
                tw_lines.append(f"{r} {len(sel[r])}")
                for m in sel[r]: tw_lines.append(fmt4(m))
            p_tw = subprocess.run([str(SCR / "twins_p1.exe"), str(mpop)], input="\n".join(tw_lines) + "\n", text=True, capture_output=True)
            log(f"  twins_p1(mpop={mpop}) rc={p_tw.returncode}: {p_tw.stderr.strip().splitlines()[-1] if p_tw.stderr.strip() else ''}")
            if p_tw.returncode == 0 and int(p_tw.stdout.strip().splitlines()[0]) >= 2: break
            mpop = max(0, mpop - 30)
        assert p_tw is not None and p_tw.returncode == 0
        tw_out = p_tw.stdout.strip().splitlines()
        fk = int(tw_out[0]); assert fk >= 2
        extra = []
        B_up = bs(U14)
        for ki in range(fk):
            vals = tw_out[1 + ki].split()
            a_v, b_v, z_v = get4(vals[0:4]), get4(vals[4:8]), get4(vals[8:12])
            assert not red(B_up, a_v)[0] and not red(B_up, b_v)[0]
            extra.append((a_v, b_v, z_v))
        twins_cache.write_text(json.dumps(extra))
    xp = dict(xold); ext_z = [z_v for _, _, z_v in extra]
    rng_xp = random.Random(314159 + boost_try * 1009)
    for r, L_m in sel.items():
        cands_m = [m for m in L_m if all(not (((m & yv).bit_count() ^ (yv >> r)) & 1) for yv in ext_z)]
        xp[r] = cands_m[0] if boost_try == 0 else rng_xp.choice(cands_m)
    def update(w): return (w & F_f8) ^ sum(((w & F_f8 & x).bit_count() % 2) << r for r, x in xp.items())
    for w in S: assert update(w) == w
    d.update(
        H_199=list(map(update, h[:n_f8])) + h[n_f8:],
        hu_199=list(map(update, u)), hv_199=list(map(update, v)),
        coeff_H_199=list(map(update, z)),
        partial_controls=[update(w) for w in d.get('partial_controls', [])],
        prefix_stage3=[(a_v, b_v) for a_v, b_v, _ in extra],
    )
    boost_file.write_text(json.dumps(d))
    log(f"STEP 4 DONE: fk={fk} L_H={len(U14)+2+fk}/{T_TARGET} (|K|={67+fk}, |R|={67+fk}, |J|=2!!)!!")

    log("STEP 5: Bank 0 retail + EXACT terminal7(protect=[p2]) + EXACT 94-gate peak_G <= 94 verification...")
    s = d
    fix12 = fix14_1219[:9] + addresses[4:7]; F1219 = fix12 + tags
    low = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
    hu_r, hv_r = s['hu_199'], s['hv_199']
    t_set = sorted(s['tail'])
    assert len(t_set) == 38
    mid_g = [g for g in range(PARTIAL_IDX + 1, 94) if g not in set(t_set)]
    rng_r = random.Random(9568 + boost_try * 31)
    B_l = bs(F1219); L_try = list(F1219)
    for g in t_set:
        for vc in (lift(hu_r[g]) ^ low[gates[g][0]], lift(hv_r[g]) ^ low[gates[g][1]]):
            if add(B_l, vc)[0]: L_try.append(vc)
    Lt = list(L_try); Blt = bs(Lt)
    if add(Blt, p2_1219)[0]: Lt.append(p2_1219)
    log(f"  d_tail=1 tail38 + [p2]: len(L_try)={len(L_try)}, len(Lt)={len(Lt)} (expected 93!!)")
    Y_d, rec_d, st_d, pm_d, fl_d = terminal7.decompose(Lt, p1_1219, addresses[4], addresses[5], addresses[6])
    log(f"  terminal7.decompose: start={st_d}/{len(Lt)}, flags={fl_d}!!")
    assert fl_d in ([3], [2, 3], [1, 3], [1, 2, 3])
    best_retail = None
    for z_i in range(40):
        mg = list(mid_g)
        if z_i > 0: rng_r.shuffle(mg)
        ord_cand = list(range(MIN_M0)) + [PARTIAL_IDX] + mg + t_set
        s['n_tail_keep'] = 38; s['protect'] = [p2_1219]; s['ord_full'] = ord_cand
        ok_sim, sim_msg = verify_stream_peak(s)
        if ok_sim:
            best_retail = (ord_cand, st_d, fl_d, sim_msg); break
        elif z_i == 0:
            log(f"  z_i=0 stream msg: {sim_msg}")
    if best_retail is None: return None
    ord_cand, st_d, fl_d, sim_msg = best_retail
    s['n_tail_keep'] = 38; s['protect'] = [p2_1219]; s['ord_full'] = ord_cand
    retail_file.write_text(json.dumps(s))
    ph_cost = ((1 << len(fl_d)) - 1) / (1 << len(fl_d))
    log(f"STEP 5 DONE: *** DIRECT terminal7 + STREAM PASS ({sim_msg}, flags={fl_d}, phase={ph_cost:.3f}p => Bank0={220+N_RESTORE+ph_cost:.3f}p!!) ***")
    return s

if not retail_file.exists():
    for _bt0 in range(4):
        if build_boost_and_retail(_bt0) is not None: break
    assert retail_file.exists()

# ============ STEP 6: STAGE 3A (71 -> 91, |K|=69, |R|=69, r=-4!!) ============
if final_file.exists():
    D_fin = json.loads(final_file.read_text())
else:
    log(f"STEP 6: Stage 3A (71 -> {T_TARGET}, |K|=69, r=-4!!)...")
    def run_solver_one(args):
        exe_path, ca, cb, cc, ka, kb, kc, free, patch, lenU, seed_i, U_snap = args
        header = f'{len(ka)} {len(kb)} {len(kc)} {lenU} {seed_i}\n'
        vecs = [ca, cb, cc, free] + ([patch] if patch is not None else []) + ka + kb + kc + U_snap
        p = subprocess.run([exe_path], input=header + '\n'.join(map(ws, vecs)) + '\n', text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:])), p.stderr.strip()
        return None
    def run_cover_isd(U_cur, T_cur, A_cur, seed):
        inp = f'{nr} {len(U_cur)} {len(T_cur)} {len(A_cur)} {seed}\n' + '\n'.join(map(ws, U_cur + T_cur + A_cur)) + '\n'
        p = subprocess.run([str(SCR / "cover_isd.exe"), "20000"], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:])), "cover_isd"
        p = subprocess.run([str(SCR / "cover.exe")], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:])), "cover"
        return None
    def gen_all_ab(U_c, T_c, A_c, seed_c, rows_c, n_masks=60):
        full = (1 << len(rows_c)) - 1; rng_a = random.Random(seed_c)
        collect = {}
        for i, row in enumerate(rows_c):
            k = next(iter(row.values())) & ~0x70
            collect.setdefault(k, []).append(i)
        groups = [sum(1 << i for i in s) for s in collect.values() if len(s) > 1]
        def diff(v):
            z = 0
            for g in groups: z |= g & (v ^ (-bool(v & g & -g)))
            return z
        def split(V):
            B = {}; new = []; K = []
            for v in V:
                r, m = add(B, diff(v), v)
                if r: new.append(v)
                else: K.append(m)
            return new, K
        def sys_l(U_l, m, v):
            R = {}; nulls = []
            for x in U_l:
                z, c = add(R, m & x, x)
                if not z: nulls.append(c)
            z, c = red(R, m & v)
            if z: return None
            return nulls, c
        J, K = split(U_c); Q, R = split(T_c); BA = bs(A_c)
        by_pairs = [g for g in groups if g.bit_count() == 2]
        nJ = len(J)
        if nJ <= 6: all_j = [apply(J, m) for m in range(1, 1 << nJ)]
        else:
            ms = [1, 2] + rng_a.sample(range(3, 1 << nJ), min(120, (1 << nJ) - 3))
            all_j = [apply(J, m) for m in ms]
        all_d = [diff(v) for v in all_j]
        ab_pairs = [(sum(bool(g & (all_d[i] | all_d[j])) for g in groups), i, j) for i in range(len(all_j)) for j in range(i + 1, len(all_j))]
        ab_pairs.sort()
        out = []
        for _, ii, jj in ab_pairs[:400]:
            a, b = all_j[ii], all_j[jj]; u, v = all_d[ii], all_d[jj]
            if sum(bool(g & u) for g in by_pairs) < sum(bool(g & v) for g in by_pairs): a, b, u, v = b, a, v, u
            sx = [u & g for g in groups] + [v & g for g in groups]
            dep = {}; disc = []
            for g in sx: add(dep, g)
            for q in Q:
                r, m = add(dep, diff(q), q)
                if not r: disc.append(m)
            res, c0 = red(dep, u & v)
            if res: continue
            groups2 = [g for g in by_pairs if (g & u) and not (g & v)]
            masks = rng_a.sample(range(1 << len(disc)), min(1 << len(disc), 2048))
            masks.sort(key=lambda m: sum(bool(g & diff(c0 ^ apply(disc, m))) for g in groups2))
            choices = masks[:n_masks]
            for sub in choices:
                c = c0 ^ apply(disc, sub); w = diff(c)
                for _rep in range(3 if len(choices) <= 16 else 1):
                    ma = mb = mc = va = vb = vc = patch = 0; ok = True
                    for g in groups:
                        dg, eg, fg = g & u, g & v, g & w
                        if not dg and not eg: continue
                        opts = [(i, j) for i in (0, 1) for j in (0, 1) if (dg & eg) ^ (-i & eg) ^ (-j & dg) == fg]
                        if not opts: ok = False; break
                        i, j = rng_a.choice(opts)
                        if dg and not eg and j: patch |= g; mb |= g; vb |= g; continue
                        if eg or j: ma |= g; va |= dg ^ (-i & g)
                        if dg or i: mb |= g; vb |= eg ^ (-j & g)
                        mc |= g; vc |= fg ^ (-(i & j) & g)
                    if not ok: continue
                    ka = sys_l(K, ma, a ^ va); kb = sys_l(K, mb, b ^ vb); kc = sys_l(R, mc, c ^ vc)
                    if not ka or not kb or not kc: continue
                    ka, aa = ka; kb, bb = kb; kc, cc = kc
                    ca, cb, cc = a ^ aa, b ^ bb, c ^ cc
                    if not red(BA, cc)[0] and all(not red(BA, x)[0] for x in kc): continue
                    free = full ^ mc ^ patch
                    for g in groups:
                        if not g & mc: free &= ~(g ^ (g & -g))
                    k0 = len(ka) - patch.bit_count() // 2
                    r_sc = k0 + len(kb) + len(kc) - free.bit_count()
                    sc = r_sc - abs(len(kc) - 45) * 0.23 - 0.27 * max(0, min(k0, len(kb)) - 43)
                    out.append((sc, (ca, cb, cc, ka, kb, kc, free, patch)))
        out.sort(key=lambda z: -z[0])
        return [x[1] for x in out]

    solved_all = False
    for boost_try in range(25):
        if boost_try > 0 or not retail_file.exists():
            if boost_try > 0: log(f"*** RE-BOOSTING (boost_try={boost_try}) ***")
            if build_boost_and_retail(boost_try) is None: continue
            if pairs_file.exists(): pairs_file.unlink()
        D = json.loads(retail_file.read_text())
        U = D['U81_199'][:] + [D['p2_199'], D['p3_199']]
        cols = [D[k][g] for g in D['first_gates'] for k in ('hu_199', 'hv_199')] + list(D.get('partial_controls', []))
        B_u = bs(U); T = U + [v for v in cols if add(B_u, v)[0]]
        assert len(T) == T_TARGET, f"len(T)={len(T)} != {T_TARGET}"
        out_s3 = [tuple(x) for x in D.get('prefix_stage3', [])]
        if pairs_file.exists(): out_s3 = [tuple(x) for x in json.loads(pairs_file.read_text())]
        for a, b in out_s3: U.append(a & b)
        log(f"  Stage 3A starting at len(U)={len(U)}/{len(T)} (boost_try={boost_try})")
        retry_bump = 0; pref_len = len(D.get('prefix_stage3', [])); bad_first = []; stalled = False; start_len = len(U)
        while len(U) < len(T):
            ts = time.time(); sd = 845000 + len(U) + retry_bump * 77773 + boost_try * 10111
            U_prior = list(U) + (bad_first if len(U) == start_len else [])
            hit = None
            if len(U) >= len(T) - 7:
                hit = run_cover_isd(U, T, U, sd)
            if hit is None and start_len <= len(U) < len(T) - 4:
                for s_off in range(4 if len(U) <= 76 else 2):
                    ab_items = gen_all_ab(U, T, U_prior, sd + 1777 + s_off * 93217, rows, n_masks=96)
                    cands = [(str(SCR / "tight_h131.exe"), ca, cb, cc, ka, kb, kc, free, patch, len(U_prior), (sd + 1777 + s_off * 93217) * 200 + i, list(U_prior))
                             for i, (ca, cb, cc, ka, kb, kc, free, patch) in enumerate(ab_items[:600])]
                    if not cands: continue
                    with ThreadPoolExecutor(max_workers=12) as ex:
                        futs = [ex.submit(run_solver_one, c) for c in cands]
                        for fut in as_completed(futs):
                            res = fut.result()
                            if res is not None:
                                hit = res; ex.shutdown(wait=False, cancel_futures=True); break
                    if hit: break
            if hit is None:
                order_solvers = [('core', 'tight_h131.exe', True, True, 520)] if len(U) == start_len else [
                    ('core', 'tight_h131.exe', True, False, 480),
                    ('rise', 'joint.exe', True, True, 200),
                    ('best', 'nextstep.exe', True, True, 120),
                    ('opt', 'many.exe', False, False, 240),
                ]
                for mod_name, exe_name, has_patch, do_sort, cap_c in order_solvers:
                    mod = {'core': core, 'rise': rise, 'best': best, 'opt': opt}[mod_name]
                    for s_off in range(6 if len(U) == start_len else 2):
                        raw_c = []
                        for idx_c, item in enumerate(mod.candidate(U, T, U_prior, sd + s_off * 93217, rows)):
                            if has_patch: ca, cb, cc, ka, kb, kc, free, patch = item
                            else: ca, cb, cc, ka, kb, kc, free = item; patch = None
                            if do_sort:
                                k0 = len(ka) - (patch.bit_count() // 2 if patch else 0)
                                r_sc = k0 + len(kb) + len(kc) - free.bit_count()
                                if mod_name == 'best' and r_sc < -3: continue
                                sc = (len(kc) * 1.5 + r_sc) if len(U) == start_len else (r_sc - abs(len(kc) - 45) * 0.23 - 0.27 * max(0, min(k0, len(kb)) - 43))
                                raw_c.append((sc, (str(SCR / exe_name), ca, cb, cc, ka, kb, kc, free, patch, len(U_prior), (sd + s_off * 93217) * 200 + idx_c, U_prior)))
                            else:
                                raw_c.append((0.0, (str(SCR / exe_name), ca, cb, cc, ka, kb, kc, free, patch, len(U_prior), (sd + s_off * 93217) * 200 + idx_c, U_prior)))
                                if len(raw_c) >= cap_c: break
                        if not raw_c: continue
                        if do_sort: raw_c.sort(key=lambda z: -z[0])
                        cands = [x[1] for x in raw_c[:cap_c]]
                        with ThreadPoolExecutor(max_workers=12) as ex:
                            futs = [ex.submit(run_solver_one, c) for c in cands]
                            for fut in as_completed(futs):
                                res = fut.result()
                                if res is not None:
                                    hit = res; ex.shutdown(wait=False, cancel_futures=True); break
                        if hit: break
                    if hit: break
            if hit is None and len(U) >= 75:
                hit = run_cover_isd(U, T, U, sd + 5000)
            if hit is None and len(out_s3) > pref_len and retry_bump < 3:
                retry_bump += 1
                log(f"  Stalled at len(U)={len(U)}/{len(T)} -> BACKTRACKING 1 step (retry_bump={retry_bump})!")
                if len(U) == start_len + 1: bad_first.append(U[-1])
                U.pop(); out_s3.pop(); pairs_file.write_text(json.dumps(out_s3))
                continue
            if hit is None:
                log(f"  boost_try={boost_try} stalled at len(U)={len(U)}/{len(T)} -> will re-boost!")
                stalled = True; break
            a, b, msg = hit
            assert not red(bs(U), a)[0] and not red(bs(U), b)[0]
            assert red(bs(U), a & b)[0] and not red(bs(T), a & b)[0]
            U.append(a & b); out_s3.append((a, b))
            pairs_file.write_text(json.dumps(out_s3))
            log(f"  Stage3A len(U)={len(U)}/{len(T)} ({time.time()-ts:.2f}s) {msg}")
        if not stalled and len(U) == len(T):
            D['stage3'] = out_s3; D_fin = D
            final_file.write_text(json.dumps(D_fin))
            log("STEP 6 DONE: Stage 3A COMPLETE!!")
            solved_all = True; break
    assert solved_all, "Stage 3A failed across all boost_try!"

# ============ STEP 7: EMIT -> RECOVER -> EMIT -> PRUNE ============
for fn in ("terminal7.py", "recover_b0.py", "emit_b0_h131.py", "factor.py"):
    shutil.copyfile(SCR / "b0_h131_depfg_r4" / fn, WORK / fn)

env = os.environ.copy(); env["PYTHONPATH"] = f"{WORK};{PEER_SOLVER};{PEER_B0}"
cut_json = WORK / "b0.cut.json"
raw_kmb = WORK / "angle_k_0_raw.kmb"
out_kmb = WORK / "angle_k_0.kmb"
log("STEP 7A: emitting stream + cut.json (Stern-ISD Stage 3B)...")
subprocess.run([sys.executable, "-u", str(WORK / "emit_b0_h131.py"), str(final_file), str(raw_kmb), str(cut_json)], env=env, check=True)
log("STEP 7B: recovering terminal phase hits.json (Stern-ISD)...")
subprocess.run([sys.executable, "-u", str(WORK / "recover_b0.py"), str(cut_json), str(final_file), str(WORK / "hits.json")], env=env, check=True)
log("STEP 7C: emitting full Bank 0 H131 KMB + pruning...")
subprocess.run([sys.executable, "-u", str(WORK / "emit_b0_h131.py"), str(raw_kmb.with_suffix('.json')), str(raw_kmb)], env=env, check=True)
subprocess.run([sys.executable, "-u", str(PEER / "prune.py"), str(raw_kmb), str(out_kmb)], env=env, check=True)
log(f"*** VICTORY!! BANK 0 H131 d_tail=1 r=4 (224.750 PAID @ 128Q => 3,068.750 TOTAL!!): {out_kmb} ***")
