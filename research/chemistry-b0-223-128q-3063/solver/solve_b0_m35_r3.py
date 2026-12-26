"""BANK 0 H131 MIN_M0=35 REDUCED-RESTORE ZERO-PAID-PHASE SOLVER (223.000 PAID @ 128Q!!):
  - N_RESTORE = 3, MIN_M0 = 35, protect = [p2], N_TAIL_KEEP = 38
  - Exact 128Q cut theorem:
      first_cut = len(T) + 7 - N_RESTORE = 90 + 7 - 3 = 94 <= 94 (128Q)
      2*MIN_M0 - n_protect = 2*35 - 1 = 69 >= 69 => LG_plateau = 92 => peak_G = 94 (128Q)!
  - Starts from b0_h131_m35_r3_v2/init.json: len(U_ch)=15 (v0), |T_ch|=19, rk(U_ch+F35)=84
  - 3 collisions (84 -> 87, m=41) => len(U) = 21 => boot_avx2 => U_58 in T0=87
  - Dynamically builds 8 links v1..v8 in T0 cap B_tail38 (|tail38| = 38) and absorbs ALL 8 into U_58 -> U_66
  - Pre-verifies terminal7.decompose (flags==[2,3]) + ZERO-PAID erase_pending + stream peak_G<=94 BEFORE Stage 3A!
  - Uses kxk_boost_v2.exe (|K|=69, ~14s) + fast Stage 3A (~70s) + Stern-ISD Stage 3B (~10s) + emit_b0_h130.py!
"""
import json, sys, os, time, random, subprocess, itertools
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

os.environ["ANGLE_PARENT"] = r"C:\Users\81808\.openclaw\gvqcc\research\candidate_3064_h130"
SCR = Path(r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch")
M_WORK = SCR / "h130_methodA"
REPO = Path(r"C:\Users\81808\.openclaw\gvqcc\research\gvqcc_repo_3122")
sys.path.insert(0, str(REPO / "research/chemistry-dual-phase-20261224/research_h130"))
sys.path.insert(0, str(REPO / "research/chemistry-dual-phase-20261224/solver"))
from check import apply, add, red, bs, complete, rank, orth, ids
from rebuild import word, addresses, M as M1219, N as N1219, redx, span, bits
import terminal7

def XX(xs):
    r = 0
    for x in xs: r ^= x
    return r
def parity(x): return x.bit_count() & 1
def ws(t): return ' '.join(f'{(t >> (64 * i)) & ((1 << 64) - 1):x}' for i in range(4))
def ws2(t): return f'{t & ((1 << 64) - 1):x} {t >> 64:x}'
M64 = (1 << 64) - 1

N_RESTORE = 3
MIN_M0 = 35
N_TAIL_KEEP = 38
T0_TARGET = 87
T_TARGET = 90
WORK = SCR / "b0_h131_m35_r3_v3"
WORK.mkdir(exist_ok=True)
t0 = time.time()
def log(*a): print(f"[B0-M35-223 {time.time()-t0:6.1f}s]", *a, flush=True)

orig = json.loads((SCR / "h133_seeds/candidate_0_H131.json").read_text())
orig_hu_f8 = orig['hu_f8']; orig_hv_f8 = orig['hv_f8']; coeff_H_f8 = orig['coeff_H_f8']
rows = [{int(k): int(v) for k, v in r.items()} for r in orig['rows']]
nr, n_f8, dimH = orig['nr'], orig['n_f8'], orig['dimH']
assert (nr, n_f8, dimH) == (227, 128, 131)
F_f8 = (1 << n_f8) - 1; full_mask = (1 << nr) - 1

wk = word(0); data30 = [wk[i] for i in range(35) if i % 7 < 6]
recipes = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]
tags = [addresses[i] & addresses[j] for i, j in recipes]
def to_rows(v1219, m): return sum((((v1219 >> rows[r][0]) & 1) << r) for r in range(m))
def lift(v):
    out = 0
    for r in ids(v):
        for a in rows[r].values(): out |= 1 << a
    return out

p1_1219 = addresses[10]; p2_1219 = p1_1219 & addresses[5]; p3_1219 = p1_1219 & addresses[6]
p1_nr, p2_nr, p3_nr = [to_rows(v, nr) for v in (p1_1219, p2_1219, p3_1219)]
fix14_1219 = [M1219] + addresses[:4] + addresses[7:] + tags
fix14_nr = [to_rows(v, nr) for v in fix14_1219]
fix13_idx = [i for i in range(14) if i != 8]
fix13_f8 = [to_rows(fix14_1219[i], n_f8) for i in fix13_idx]
fix17_1219 = fix14_1219 + addresses[4:7]
fix12_1219 = fix17_1219[:9] + fix17_1219[14:]

lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]
coeff_L = orig['coeff_L']; orig_gates = orig['gates']

init_d = json.loads((WORK / "init.json").read_text())
perm = init_d['perm']; U_ch = init_d['U_ch']; G_ch = init_d['G_ch']; V_ch = init_d['V_ch']; T_ch = init_d['T_ch']
gates = [orig_gates[i] for i in perm]
hu_f8 = [orig_hu_f8[i] for i in perm]; hv_f8 = [orig_hv_f8[i] for i in perm]
tms = [t for _, _, t in gates]
first_gates = list(range(MIN_M0))
rem_pool = [g for g in range(MIN_M0, 94) if g not in set(T_ch)]
E_lo1 = [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if (t >> j & 1) and (pv & 1)) for j in range(30)]
fix17_f = fix13_f8 + [1 << 128, 1 << 131, (1 << 132) | (1 << 129), (1 << 133) | (1 << 130)]
fix18_p2 = fix17_f + [1 << 129]
um_r = [hu_f8[i] | (pt2L7(p) << 131) for i, (p, q, t) in enumerate(gates)]
vm_r = [hv_f8[i] | (pt2L7(q) << 131) for i, (p, q, t) in enumerate(gates)]
F_v = [hu_f8[i] for i in first_gates] + [hv_f8[i] for i in first_gates]
assert rank(U_ch + F_v) == 84, f"Expected rk=84, got {rank(U_ch + F_v)}"

def intersect_f8(S1, S2): return orth(orth(S1, n_f8) + orth(S2, n_f8), n_f8)
def proj_f8(gs):
    vecs = list(fix18_p2) + [v for g in gs for v in (um_r[g], vm_r[g])]
    Bhi = {}; out = []
    for v in vecs:
        r, cm = red(Bhi, v >> 128, v, add=True)
        if r == 0: out.append(cm)
    return [v for v, _ in bs(out).values()]

def call_target_step(U_vecs, P_checks, Q_checks, n_bits, max_trials=5000000, seed=42, pair=False):
    d = len(U_vecs); m = len(P_checks)
    piP_loc = [sum((((p >> b) & 1) << pi) for pi, p in enumerate(P_checks)) for b in range(n_bits)]
    piQ_loc = [sum((((qc >> b) & 1) << qi) for qi, qc in enumerate(Q_checks)) for b in range(n_bits)]
    lines = [f"{d} {m} {max_trials} {seed:x}"]
    for i in range(d):
        lines.append(" ".join(f"{apply(piP_loc, U_vecs[i] & U_vecs[j]) & M64:x} {apply(piP_loc, U_vecs[i] & U_vecs[j]) >> 64:x}" for j in range(d)))
    for i in range(d):
        lines.append(" ".join(f"{apply(piQ_loc, U_vecs[i] & U_vecs[j]):x}" for j in range(d)))
    exe = (M_WORK / "collision_big.exe") if pair else (SCR / ("boot_avx2.exe" if (d <= 58 and m <= 64) else "target_step_omp.exe"))
    p = subprocess.run([str(exe)], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    toks = p.stdout.decode().strip().split()
    if len(toks) < 4: return None
    if pair: return tuple(int(x, 16) for x in toks)
    return (int(toks[0], 16) | (int(toks[1], 16) << 64)), (int(toks[2], 16) | (int(toks[3], 16) << 64))

def find_links_2out_6in(P_chk, U_cur, seed=42):
    """Find 2 outside links (v1, v2) + 6 in-U links (v3..v8) ALL inside B_tail38 (|tail38|=38)!!"""
    rng = random.Random(seed)
    piP_c = [sum((((p >> b) & 1) << i) for i, p in enumerate(P_chk)) for b in range(n_f8)]
    T0_space = orth(P_chk, n_f8)
    C = list(fix13_f8) + list(V_ch)
    tail = set(T_ch)
    lks_out = []
    # Steps 1..2: 2 outside links v1_out, v2_out in Q(C) cap B_tail (NOT required to be in T0!)
    for st in (1, 2):
        Bc = bs(C)
        Qs = [C[i] & C[j] for i in range(len(C)) for j in range(i) if add(Bc, C[i] & C[j])[0]]
        Bf = bs(U_cur + E_lo1 + lks_out)
        rem_g = [g for g in range(MIN_M0, 94) if g not in tail]
        t_list = sorted(tail)
        cols = list(fix18_p2) + list(V_ch) + lks_out + [v for g in t_list for v in (um_r[g], vm_r[g])] + [v for g in rem_g for v in (um_r[g], vm_r[g])]
        o_st = len(fix18_p2) + len(V_ch) + len(lks_out) + 2 * len(t_list)
        Bb = {}; deps = []
        for idx, v in enumerate(cols):
            r, cm = red(Bb, v, 1 << idx, add=True)
            if r == 0: deps.append(cm)
        for qi, vq in enumerate(Qs):
            r, cm = red(Bb, vq, 1 << (len(cols) + qi), add=True)
            if r == 0: deps.append(cm)
        M_EV = sum(1 << (2 * i) for i in range(len(rem_g)))
        best_o = None
        for _ in range(40):
            og = list(range(len(rem_g))); rng.shuffle(og)
            arr = deps[:]; piv = 0
            for gi in og:
                for side in (0, 1):
                    if piv == len(arr): break
                    bit = 1 << (o_st + 2 * gi + side)
                    fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                    if fnd != -1:
                        arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                        for r in range(len(arr)):
                            if r != piv and (arr[r] & bit): arr[r] ^= pv
                        piv += 1
            for i in range(len(arr)):
                vi = arr[i]
                for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, min(len(arr), i + 20))]:
                    qm = cand >> len(cols)
                    if not qm: continue
                    m = (cand >> o_st) & ((1 << (2 * len(rem_g))) - 1)
                    aw = ((m | (m >> 1)) & M_EV).bit_count()
                    if best_o is None or aw < best_o[0]:
                        vv = apply(Qs, qm)
                        if red(Bf, vv)[0]:
                            best_o = (aw, vv, {rem_g[b >> 1] for b in ids(m)})
            if best_o and best_o[0] <= (8 if st == 1 else 4): break
        if best_o is None or len(tail) + best_o[0] > 37: return None
        tail |= best_o[2]; C.append(best_o[1]); lks_out.append(best_o[1])

    lks_in = []
    # Steps 3..8: 6 in-U links ALL inside T0 cap B_tail38!
    for st in range(3, 9):
        Bc = bs(C)
        Qs = [C[i] & C[j] for i in range(len(C)) for j in range(i) if add(Bc, C[i] & C[j])[0]]
        Bp = {}; in_T0 = []
        Bf = bs(U_cur + E_lo1 + lks_out + lks_in)
        for v in Qs:
            r, cm = red(Bp, apply(piP_c, v), v, add=True)
            if r == 0 and red(Bf, cm)[0]: in_T0.append(cm)
        if not in_T0: return None
        if len(tail) == 38:
            Bt = proj_f8(sorted(tail))
            Is = intersect_f8(C + Qs, intersect_f8(T0_space, Bt))
            vc = [vv for vv in Is if red(Bf, vv)[0]]
            if not vc: return None
            C.append(vc[0]); lks_in.append(vc[0])
            continue
        rem_g = [g for g in range(MIN_M0, 94) if g not in tail]
        t_list = sorted(tail)
        B_t0 = bs(list(fix18_p2) + list(V_ch) + lks_out + lks_in + [v for g in t_list for v in (um_r[g], vm_r[g])])
        B_t0_r = {k: (v, 0) for k, (v, _) in B_t0.items()}
        hit0 = None
        for qi, vq in enumerate(in_T0):
            r, cm = red(B_t0_r, vq, 1 << qi, add=True)
            if r == 0:
                vv = apply(in_T0, cm)
                if red(Bf, vv)[0]: hit0 = vv; break
        if hit0 is not None:
            C.append(hit0); lks_in.append(hit0)
            continue
        cols = list(fix18_p2) + list(V_ch) + lks_out + lks_in + [v for g in t_list for v in (um_r[g], vm_r[g])] + [v for g in rem_g for v in (um_r[g], vm_r[g])]
        o_start = len(fix18_p2) + len(V_ch) + len(lks_out) + len(lks_in) + 2 * len(t_list)
        Bb = {}; deps = []
        for idx, v in enumerate(cols):
            r, cm = red(Bb, v, 1 << idx, add=True)
            if r == 0: deps.append(cm)
        for qi, vq in enumerate(in_T0):
            r, cm = red(Bb, vq, 1 << (len(cols) + qi), add=True)
            if r == 0: deps.append(cm)
        budget = 38 - len(tail)
        M_EV = sum(1 << (2 * i) for i in range(len(rem_g)))
        best_c = None
        for _ in range(30):
            og = list(range(len(rem_g))); rng.shuffle(og)
            arr = deps[:]; piv = 0
            for gi in og:
                for side in (0, 1):
                    if piv == len(arr): break
                    bit = 1 << (o_start + 2 * gi + side)
                    fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                    if fnd != -1:
                        arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                        for r in range(len(arr)):
                            if r != piv and (arr[r] & bit): arr[r] ^= pv
                        piv += 1
            for i in range(len(arr)):
                vi = arr[i]
                for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, min(len(arr), i + 20))]:
                    qm = cand >> len(cols)
                    if not qm: continue
                    m = (cand >> o_start) & ((1 << (2 * len(rem_g))) - 1)
                    aw = ((m | (m >> 1)) & M_EV).bit_count()
                    if aw <= budget and (best_c is None or aw < best_c[0]):
                        vv = apply(in_T0, qm)
                        if red(Bf, vv)[0]:
                            best_c = (aw, vv, {rem_g[b >> 1] for b in ids(m)})
            if best_c and best_c[0] <= 2: break
        if best_c is None: return None
        aw, vv, ngs = best_c
        tail |= ngs
        C.append(vv); lks_in.append(vv)
    if len(tail) < 38:
        pad = [g for g in range(MIN_M0, 94) if g not in tail]
        tail |= set(pad[:38 - len(tail)])
    assert len(tail) == 38
    return lks_out, lks_in, sorted(tail)

# ============ STEP 1: COMPACT U_15 -> U_21 -> U_58 WITH 8-LINK CHECK ============
pair_file = WORK / "pair.json"
if pair_file.exists():
    U_cp, G_cp, P_cp, lks_out, links_6, tail38 = json.loads(pair_file.read_text())
    log(f"Loaded cached pair.json: len(U_cp)={len(U_cp)}, m={len(P_cp)}, len(tail38)={len(tail38)}")
else:
    log("STEP 1: 3 collisions (rk=84 -> T0=87, m=41, u=21) + 2-out+6-in link check + boot U_21 -> U_58...")
    rng_c = random.Random(20261224 + 9911)
    U_cp = None
    for outer in range(400):
        U19 = list(U_ch); G19 = list(G_ch); ok19 = True
        while rank(U19 + F_v) < 86:
            P19 = orth(U19 + F_v, n_f8)
            res = call_target_step(U19, P19, orth(U19 + E_lo1, n_f8)[:60], n_f8, 25000000, rng_c.getrandbits(48), True)
            if not res: ok19 = False; break
            a, b, c, dd = res
            for x, y in [(a, b), (c, dd)]:
                p = apply(U19, x) & apply(U19, y)
                if rank(U19 + E_lo1 + [p]) != len(U19) + 31: ok19 = False; break
                U19.append(p); G19.append((x, y, p))
            if not ok19: break
        if not ok19 or rank(U19 + F_v) != 86: continue
        P19 = orth(U19 + F_v, n_f8); Q19 = orth(U19 + E_lo1, n_f8)[:60]
        for br in range(6):
            res = call_target_step(U19, P19, Q19, n_f8, 25000000, rng_c.getrandbits(48), True)
            if not res: continue
            U = list(U19); G = list(G19); ok21 = True
            a, b, c, dd = res
            for x, y in [(a, b), (c, dd)]:
                p = apply(U, x) & apply(U, y)
                if rank(U + E_lo1 + [p]) != len(U) + 31: ok21 = False; break
                U.append(p); G.append((x, y, p))
            if not ok21 or rank(U + F_v) != T0_TARGET: continue
            P = orth(U + F_v, n_f8)
            assert len(P) == 41 and len(U) == 21
            chk = find_links_2out_6in(P, U, seed=rng_c.getrandbits(32))
            if chk is None:
                log(f"  outer={outer} br={br}: u=21 found, links miss")
                continue
            lo2, lks6, tl38 = chk
            log(f"*** GOLDEN U_21 at outer={outer} br={br}: 2-OUT + 6-IN LINKS IN B_tail38!! Booting 21 -> 58... ***")
            Ug = list(U); Gg = list(G); ok_g = True
            while len(Ug) < 58:
                mt = 40000000 if len(Ug) <= 23 else max(300000, 1 << max(0, 51 - len(Ug)))
                n_try = 10 if len(Ug) <= 23 else 3
                res_g = None
                Q_cur = orth(Ug + E_lo1 + lo2 + lks6, n_f8)[:60]
                for _ in range(n_try):
                    res_g = call_target_step(Ug, P, Q_cur, n_f8, mt, rng_c.getrandbits(48), False)
                    if res_g: break
                if not res_g:
                    log(f"    boot stall at len(Ug)={len(Ug)}")
                    ok_g = False; break
                pg = apply(Ug, res_g[0]) & apply(Ug, res_g[1])
                assert rank(Ug + E_lo1 + lo2 + lks6 + [pg]) == len(Ug) + 39
                Ug.append(pg); Gg.append((res_g[0], res_g[1], pg))
                if len(Ug) in (22, 25, 35, 50, 58): log(f"    boot len(Ug)={len(Ug)}/58")
            if ok_g and len(Ug) == 58:
                U_cp, G_cp, P_cp, lks_out, links_6, tail38 = Ug, Gg, P, lo2, lks6, tl38
                pair_file.write_text(json.dumps([U_cp, G_cp, P_cp, lks_out, links_6, tail38]))
                log("STEP 1 DONE: GOLDEN U_58 + 2-OUT + 6-IN LINKS SAVED!!")
                break
        if U_cp is not None: break
    assert U_cp is not None

# ============ STEP 2: ABSORB 8 LINKS INTO U_66 + LIFT + s94 + PRE-VERIFY ZERO-PAID erase_pending! ============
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

def check_zero_paid_tail(hu_c, hv_c, tl38):
    x_l = addresses[4]; y_l = addresses[5] ^ p2_1219; z_l = addresses[6] ^ p3_1219
    L7 = [x_l, y_l, z_l, x_l & y_l, x_l & z_l, y_l & z_l, x_l & y_l & z_l]
    u_m = [lift(hu_c[i]) ^ apply(L7, pt2L7(gates[i][0])) for i in range(94)]
    v_m = [lift(hv_c[i]) ^ apply(L7, pt2L7(gates[i][1])) for i in range(94)]
    L = list(fix12_1219) + list(tags) + [p2_1219]
    BL = bs(L)
    for g in tl38:
        for vc in (u_m[g], v_m[g]):
            if add(BL, vc)[0]: L.append(vc)
    try:
        Y, _, start, _, flags = terminal7.decompose(L, p1_1219, *addresses[4:7])
    except AssertionError as e:
        return False, f"t7_fail({e})"
    if flags != [2, 3]: return False, f"flags={flags}"
    F_b = [apply(L, i) for i in Y[:start]]
    R0, R1 = [apply(L, i) for i in Y[start:]]
    B_FR = bs(F_b + [R0, R1])
    def wt(gi):
        return (redx(B_FR, u_m[gi]) >> len(F_b)) | (redx(B_FR, v_m[gi]) >> len(F_b))
    g0 = [g for g in tl38 if wt(g) & 1]
    g1 = [g for g in tl38 if wt(g) == 2]
    g2 = [g for g in tl38 if wt(g) == 0]
    def ep(U_l, gs, tgt):
        pend = wk.copy()
        for j in range(6, 35, 7): pend[j] ^= pend[j - 1]
        for gi in gs:
            for j in bits(gates[gi][2]): pend[j + j // 6] ^= u_m[gi] & v_m[gi]
        outs = [x ^ (x ^ w) << 1219 for x, w in zip(pend, wk)]
        for j in range(6, 35, 7): outs[j] ^= wk[j - 1] << 1219
        A = [x | x << 1219 for x in U_l] + outs
        Q = {}; goal = tgt | tgt << 1219
        for i, a in enumerate(A):
            for j, b in enumerate(A[:i + 1]): add(Q, a & b, 1)
            if not red(Q, goal)[0]: return True, len(Q)
        return False, len(Q)
    ok1, dQ1 = ep(F_b + [R1], g1 + g2, R0)
    if not ok1: return False, f"ep1_fail({dQ1})"
    ok2, dQ2 = ep(F_b, g2, R1)
    if not ok2: return False, f"ep2_fail({dQ2})"
    return True, f"ZERO_PAID_PASS(lenL={len(L)}, start={start}, g=({len(g0)},{len(g1)},{len(g2)}), dQ=({dQ1},{dQ2}))"

new_file = WORK / "new.json"
if new_file.exists():
    D_new = json.loads(new_file.read_text())
    log(f"Loaded cached new.json: len(U_nr)={len(D_new['U81_199'])}")
else:
    log("STEP 2: Absorbing 8 links into U_66 + s94 + ZERO-PAID erase_pending verification...")
    _col_grp = {}
    for _ri, _row in enumerate(rows):
        if _ri < n_f8: continue
        _col_grp.setdefault(next(iter(_row.values())) & ~0x70, []).append(_ri)
    _idx160 = list(range(n_f8)) + [_s[0] for _s in _col_grp.values()]
    def to160(v_nr): return sum((((v_nr >> _r) & 1) << _i) for _i, _r in enumerate(_idx160))
    def cover_160(U_nr_list, v_nr_target, seed):
        U160 = [to160(u) for u in U_nr_list]; vt160 = to160(v_nr_target)
        T160 = U160 + [vt160]; BL160 = bs(U160)
        for off in range(20):
            inp = f"160 {len(U160)} {len(T160)} {len(U160)} {seed + off * 97}\n" + "\n".join(map(ws, U160 + T160 + U160)) + "\n"
            p = subprocess.run([str(SCR / "cover.exe")], input=inp, text=True, capture_output=True)
            if p.returncode == 0:
                r = [int(t, 16) for t in p.stdout.split()]
                av = sum(w << (64 * i) for i, w in enumerate(r[:4]))
                bv = sum(w << (64 * i) for i, w in enumerate(r[4:]))
                ra, am = red(BL160, av); rb, bm = red(BL160, bv)
                if ra == 0 and rb == 0:
                    p_nr = apply(U_nr_list, am) & apply(U_nr_list, bm)
                    if red(bs(U_nr_list), p_nr)[0] and not red(bs(U_nr_list + [v_nr_target]), p_nr)[0]:
                        return am, bm, p_nr
        return None
    def eval_vec(x):
        return (sum(parity(q & x) << i for i, q in enumerate(hu_f8)),
                sum(parity(q & x) << i for i, q in enumerate(hv_f8)),
                sum(parity(q & x) << i for i, q in enumerate(coeff_H_f8)))
    def call_s94(U_free, hv_K, cH_K, x0, tgt0):
        hu0, hv0, cH0 = eval_vec(x0)
        lines = [f"{len(U_free)} {len(hv_K)} {1<<24} 1",
                 f"{tgt0:x} {hu0 & M64:x} {hu0 >> 64:x} {hv0 & M64:x} {hv0 >> 64:x} {cH0:x}",
                 " ".join(f"{t:x}" for t in tms)]
        for u in U_free:
            hu, hv, cH = eval_vec(u)
            lines.append(f"{hu & M64:x} {hu >> 64:x} {hv & M64:x} {hv >> 64:x} {cH:x}")
        for hv, cH in zip(hv_K, cH_K): lines.append(f"{hv & M64:x} {hv >> 64:x} {cH:x}")
        p = subprocess.run([str(SCR / "s94.exe")], input=("\n".join(lines) + "\n").encode(), capture_output=True)
        if p.returncode != 0 or not p.stdout.strip(): return None
        m_hex, cm_hex = p.stdout.decode().strip().splitlines()[0].split()[:2]
        return int(m_hex, 16), int(cm_hex, 16)

    order = list(range(n_f8, nr))
    D_new = None
    for trial in range(60):
        def map_mask(m_f8):
            out = 0
            for b in ids(m_f8): out |= 1 << (fix13_idx[b] if b < 13 else b + 1)
            return out
        rng_p1 = random.Random(777111 + trial * 101)
        U_nr = list(fix14_nr); G_nr = []
        n_ch_g = len(G_ch)
        for am, bm, pv in G_cp[:n_ch_g]:
            am2, bm2 = map_mask(am), map_mask(bm)
            p_nr = apply(U_nr, am2) & apply(U_nr, bm2)
            assert (p_nr & F_f8) == pv
            G_nr.append((am2, bm2, p_nr)); U_nr.append(p_nr)
        B_uch_f8 = {}
        for j in range(len(U_nr)):
            if j != 8: add(B_uch_f8, U_nr[j] & F_f8, 1 << j)
        V_ch_nr = [apply(U_nr, red(B_uch_f8, vc)[1]) for vc in V_ch]
        for am, bm, pv in G_cp[n_ch_g:]:
            am2, bm2 = map_mask(am), map_mask(bm)
            if rng_p1.getrandbits(1): am2 ^= 1 << 8
            if rng_p1.getrandbits(1): bm2 ^= 1 << 8
            p_nr = apply(U_nr, am2) & apply(U_nr, bm2)
            assert (p_nr & F_f8) == pv
            G_nr.append((am2, bm2, p_nr)); U_nr.append(p_nr)
        fix13_nr = [fix14_nr[i] for i in fix13_idx]
        C_f8 = list(fix13_f8) + list(V_ch); C_nr = list(fix13_nr) + list(V_ch_nr)
        lks_out_nr = []
        for vo in lks_out:
            B_q0 = {}
            for ii in range(len(C_f8)):
                for jj in range(ii + 1): add(B_q0, C_f8[ii] & C_f8[jj], C_nr[ii] & C_nr[jj])
            rq0, vo_nr = red(B_q0, vo)
            assert rq0 == 0 and (vo_nr & F_f8) == vo
            C_f8.append(vo); C_nr.append(vo_nr); lks_out_nr.append(vo_nr)
        ok_lk = True
        for li, v_lk_f8 in enumerate(links_6):
            B_q = {}
            for ii in range(len(C_f8)):
                for jj in range(ii + 1): add(B_q, C_f8[ii] & C_f8[jj], C_nr[ii] & C_nr[jj])
            rq, v_lk_nr = red(B_q, v_lk_f8)
            assert rq == 0 and (v_lk_nr & F_f8) == v_lk_f8
            res160 = cover_160(U_nr, v_lk_nr, 888001 + trial * 131 + li * 37)
            if res160 is None: ok_lk = False; break
            am_nr, bm_nr, p_nr = res160
            G_nr.append((am_nr, bm_nr, p_nr)); U_nr.append(p_nr)
            C_f8.append(v_lk_f8); C_nr.append(v_lk_nr)
        if not ok_lk: continue
        U_nop1 = [U_nr[i] for i in range(len(U_nr)) if i != 8]
        U_con = U_nop1 + lks_out_nr
        X = [u & F_f8 for u in U_con]
        if rank(X + E_lo1) != 96: continue
        kk = orth(X + hu_f8, n_f8)
        hvk = [eval_vec(e) for e in kk]
        hv_k = [b for a, b, c in hvk]; ch_k = [c for a, b, c in hvk]
        point = {}; ok_s2 = True
        for n_i, r in enumerate(order):
            row = rows[r]; a0 = row[0]
            A = X.copy(); b = [(w >> r) & 1 for w in U_con]
            if len(row) == 2:
                A += E_lo1
                b.extend(((w >> a0) ^ (w >> row[1]) ^ (coeff_L >> (7 * j))) & 1 for j, w in enumerate(data30))
            x, free = solve_gf2(A, b, n_f8)
            if x is None: ok_s2 = False; break
            tmp = bs(kk); uf = [a for a in free if add(tmp, a)[0]]
            target = sum(((w >> a0) & 1) << j for j, w in enumerate(data30))
            res = call_s94(uf, hv_k, ch_k, x, target)
            if res is None:
                order.remove(r); order.insert(0, r); ok_s2 = False; break
            point[r] = x ^ apply(uf, res[0]) ^ apply(kk, res[1])
        if not ok_s2: continue
        def extend(zv): return zv + sum(((zv & t).bit_count() % 2) << i for i, t in point.items())
        hu = list(map(extend, hu_f8)); hv = list(map(extend, hv_f8)); co = list(map(extend, coeff_H_f8))
        allH = [extend(1 << i) for i in range(n_f8)] + [p1_nr, p2_nr, p3_nr]
        low = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
        mix = [(lift(u) ^ low[p]) & (lift(vv) ^ low[q]) for u, vv, (p, q, t) in zip(hu, hv, gates)]
        for j, w in enumerate(data30):
            got = lift(co[j]) ^ low[(coeff_L >> (7 * j)) & 127] ^ XX(mix[i] for i, t in enumerate(tms) if t >> j & 1)
            assert got == w
        ok_ep, ep_msg = check_zero_paid_tail(hu, hv, tail38)
        log(f"  trial={trial}: ALL 30 outputs exact! tail check: {ep_msg}")
        if not ok_ep: continue
        mid_g = [g for g in range(MIN_M0, 94) if g not in set(tail38)]
        ord_full = list(range(MIN_M0)) + mid_g + list(tail38)
        D_new = dict(
            bank=0, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH, gates=gates, coeff_L=coeff_L,
            hu_199=hu, hv_199=hv, coeff_H_199=co, H_199=allH, U81_199=U_nr, U144_gates=G_nr,
            p1_199=p1_nr, p2_199=p2_nr, p3_199=p3_nr, fix14_199=fix14_nr,
            first_gates=first_gates, min_m0=MIN_M0, p1_mask=0, p1_fix14_mask=0, p1_is_a10=True,
            n_tail_keep=N_TAIL_KEEP, n_restore=N_RESTORE, keep_p1=True, protect=[p2_1219],
            lks_out_nr=lks_out_nr, tail=tail38, ord_full=ord_full, trial=trial
        )
        new_file.write_text(json.dumps(D_new))
        log(f"*** STEP 2 DONE: ZERO-PAID TAIL VERIFIED ON trial={trial} ({ep_msg})!! ***")
        break
    assert D_new is not None

# ============ STEP 3: s2all + kxk_boost_v2 (|K|=69) + ZERO-BACKTRACK STAGE 3A (71 -> 90) ============
U_nr = D_new['U81_199']; H_cur = D_new['H_199']; hu_cur = D_new['hu_199']; hv_cur = D_new['hv_199']; cH_cur = D_new['coeff_H_199']
U_nop1 = [U_nr[i] for i in range(len(U_nr)) if i != 8]
U_con = U_nop1 + D_new['lks_out_nr']
Y = orth([q & F_f8 for q in U_con + E_lo1], n_f8)
X = orth([q & F_f8 for q in U_con], n_f8)
assert len(Y) == 32
xsol = {r: sum(((H_cur[i] >> r) & 1) << i for i in range(n_f8)) for r in range(n_f8, nr)}
Z_str = " ".join(f"{t:x}" for t in tms)

pa_file = WORK / "pa_init.json"
if pa_file.exists():
    pa = {int(k): v for k, v in json.loads(pa_file.read_text()).items()}
else:
    def ev_s2(t):
        a, b, c = [sum(parity(q & t) << i for i, q in enumerate(V)) for V in [hu_f8, hv_f8, coeff_H_f8]]
        return f'{a & M64:x} {a >> 64:x} {b & M64:x} {b >> 64:x} {c:x}'
    def _run_s2(r):
        B_loc = Y if len(rows[r]) == 2 else X
        x = xsol[r]
        t_rhs = sum(((m >> r) & 1) << j for j, m in enumerate(cH_cur)) ^ XX(t for a, b, t in zip(hu_cur, hv_cur, tms) if (a & b) >> r & 1)
        fields = [f'{len(B_loc)} 0 1 1', f'{t_rhs:x} {ev_s2(x)}', Z_str, *map(ev_s2, B_loc)]
        q = subprocess.run([str(SCR / "s2all.exe")], input='\n'.join(fields) + '\n', capture_output=True, text=True, check=True)
        ans = [x ^ apply(B_loc, int(row.split()[0], 16)) for row in q.stdout.splitlines()]
        assert x in ans
        return r, ans
    pa = {}
    with ThreadPoolExecutor(max_workers=12) as ex:
        for r, ans in ex.map(_run_s2, range(n_f8, nr)): pa[r] = ans
    pa_file.write_text(json.dumps({str(k): v for k, v in pa.items()}))
pa = {r: [xsol[r]] + [m for m in h if m != xsol[r]] for r, h in pa.items()}
log(f"s2all DONE: multi={sum(len(v)>1 for v in pa.values())}/{nr-n_f8}, total_masks={sum(len(v) for v in pa.values())}")

groups = {}
for r in range(n_f8, nr):
    sig = tuple((u >> r) & 1 for u in U_nr)
    groups.setdefault(sig, 0); groups[sig] |= 1 << r
GG = list(groups.values())
def diff(v):
    out = 0
    for g in GG:
        f0 = g & -g
        out |= g & (v ^ -bool(v & f0))
    return out

U_base = list(U_nr) + [p2_nr, p3_nr]
T_init = list(U_base)
BT = bs(T_init)
for i in first_gates:
    for v in (hu_cur[i], hv_cur[i]):
        if add(BT, v)[0]: T_init.append(v)
assert len(T_init) == T_TARGET, f"len(T_init)={len(T_init)} != {T_TARGET}"
log(f"len(U_base)={len(U_base)}, len(T)={len(T_init)}, |GG|={len(GG)}")

s3a_file = WORK / "stage3a_done.json"
if s3a_file.exists():
    sd_a = json.loads(s3a_file.read_text())
    U = sd_a["U"]; pre_pairs = sd_a["pre_pairs"]; H_cur = sd_a["H_cur"]
    hu_cur = sd_a["hu_cur"]; hv_cur = sd_a["hv_cur"]; cH_cur = sd_a["cH_cur"]; T = sd_a["T"]
else:
    kxk_file = WORK / "kxk_state.json"
    if kxk_file.exists():
        st_k = json.loads(kxk_file.read_text())
        U = st_k["U"]; pre_pairs = st_k["pre_pairs"]; H_cur = st_k["H_cur"]
        hu_cur = st_k["hu_cur"]; hv_cur = st_k["hv_cur"]; cH_cur = st_k["cH_cur"]; T = st_k["T"]
        pa = {int(k): v for k, v in st_k["pa"].items()}
    else:
        def apply_hit(lines_out, U_t, pre_t, H_t, hu_t, hv_t, cH_t, T_t, pa_t):
            mk, tk, c1, c2 = map(int, lines_out[0].split())
            a = sum(int(x, 16) << (64 * j) for j, x in enumerate(lines_out[1].split()))
            b = sum(int(x, 16) << (64 * j) for j, x in enumerate(lines_out[2].split()))
            pv = a & b; pf = pv & F_f8
            pn = {}
            for r in range(n_f8, nr):
                want = ((pv >> r) & 1) ^ (c1 & ((p1_nr >> r) & 1))
                pn[r] = [m for m in pa_t[r] if parity(pf & m) == want]
                assert pn[r]
            changed = {r: pn[r][0] ^ pa_t[r][0] for r in range(n_f8, nr) if pn[r][0] != pa_t[r][0]}
            if changed:
                def pv_fn(w):
                    wf = w & F_f8
                    for r, dm in changed.items():
                        if parity(wf & dm): w ^= 1 << r
                    return w
                assert all(pv_fn(u) == u for u in U_t)
                H_t = [pv_fn(w) for w in H_t]; hu_t = [pv_fn(w) for w in hu_t]
                hv_t = [pv_fn(w) for w in hv_t]; cH_t = [pv_fn(w) for w in cH_t]; T_t = [pv_fn(w) for w in T_t]
            assert not red(bs(T_t), pv)[0] and red(bs(U_t), pv)[0]
            U_t.append(pv); pre_t.append([a, b])
            return mk, tk, U_t, pre_t, H_t, hu_t, hv_t, cH_t, T_t, pn

        pa_s0 = {k: list(v) for k, v in pa.items()}
        H0, hu0_s, hv0_s, cH0_s, T0_s = list(H_cur), list(hu_cur), list(hv_cur), list(cH_cur), list(T_init)
        best_state = None
        for k_att in range(5):
            U_t = list(U_base); pre_t = []; pa_t = {k: list(v) for k, v in pa_s0.items()}
            H_t, hu_t, hv_t, cH_t, T_t = list(H0), list(hu0_s), list(hv0_s), list(cH0_s), list(T0_s)
            for kstep in range(5):
                B_d = {}; K = []
                for t in U_t:
                    r, m = add(B_d, diff(t), t)
                    if not r: K.append(m)
                if len(K) >= 69: break
                T_orth = orth([t & F_f8 for t in T_t], n_f8)
                fixed = [(r, pa_t[r][0]) for r in range(n_f8, nr) if len(pa_t[r]) == 1]
                U_nf_items = sorted(bs([u & F_f8 for u in U_t]).items(), reverse=True)
                multi = sorted([(r, pa_t[r]) for r in range(n_f8, nr) if len(pa_t[r]) > 1], key=lambda x: len(x[1]))
                tries = 40000 if len(K) <= 67 else 250000
                inp = [f"{n_f8} {nr} {len(K)} {len(T_orth)} {len(fixed)} {len(multi)} {len(U_nf_items)} {930000 + k_att*7919 + kstep*131} {tries} {nr-n_f8}"]
                inp.append(ws(p1_nr)); inp.append(ws(0))
                for k in K: inp.append(ws(k))
                for o in T_orth: inp.append(ws2(o))
                for b_idx, (vec, _) in U_nf_items: inp.append(f"{b_idx} {ws2(vec)}")
                for r, m in fixed: inp.append(f"{r} {ws2(m)}")
                for r, ms in multi:
                    inp.append(f"{r} {len(ms)}")
                    for m in ms: inp.append(ws2(m))
                ts = time.time()
                p_res = subprocess.run([str(M_WORK / "kxk_boost_v2.exe")], input="\n".join(inp) + "\n", capture_output=True, text=True)
                if p_res.returncode != 0:
                    log(f"  att={k_att} kxk step {kstep} (|K|={len(K)}, fixed={len(fixed)}): no hit ({time.time()-ts:.1f}s)")
                    break
                mk, tk, U_t, pre_t, H_t, hu_t, hv_t, cH_t, T_t, pa_t = apply_hit(
                    p_res.stdout.strip().splitlines(), U_t, pre_t, H_t, hu_t, hv_t, cH_t, T_t, pa_t)
                log(f"  att={k_att} KxK HIT #{kstep+1} ({time.time()-ts:.1f}s): |K|->{len(K)+1}, len(U)={len(U_t)}/{len(T_t)}, multi->{mk}, fixed->{nr-n_f8-mk}")
            B_d = {}; K_f = []
            for t in U_t:
                r, m = add(B_d, diff(t), t)
                if not r: K_f.append(m)
            mk_f = sum(len(v) > 1 for v in pa_t.values())
            if best_state is None or (len(K_f), mk_f) > best_state[0]:
                best_state = ((len(K_f), mk_f), U_t, pre_t, H_t, hu_t, hv_t, cH_t, T_t, pa_t)
            if len(K_f) >= 69: break
        (k_got, mk_got), U, pre_pairs, H_cur, hu_cur, hv_cur, cH_cur, T, pa = best_state
        # Re-verify zero-paid tail after KxK pivot!
        ok_ep, ep_msg = check_zero_paid_tail(hu_cur, hv_cur, tail38)
        log(f"Boost DONE: |K|={k_got}, len(U)={len(U)}/{len(T)}, multi={mk_got}, tail={ep_msg}!!")
        assert ok_ep, f"Zero-paid tail lost after KxK pivot: {ep_msg}"
        kxk_file.write_text(json.dumps({
            "U": U, "pre_pairs": pre_pairs, "H_cur": H_cur,
            "hu_cur": hu_cur, "hv_cur": hv_cur, "cH_cur": cH_cur, "T": T,
            "pa": {str(k): v for k, v in pa.items()}
        }))

    def setup(A, T_s):
        B = {}; J = []; K = []
        for t in A:
            r, m = add(B, diff(t), t)
            if r: J.append(t)
            else: K.append(m)
        BA = bs(A); V = [v for v in T_s if add(BA, v)[0]]
        return J, K, V

    def exact_class(ax, bx, z, mask, K, rng):
        def split(w, m, ref):
            B = {}; U0 = []
            for t in K:
                r, v = add(B, t & m, t)
                if not r: U0.append(v)
            r, v = red(B, (w ^ ref) & m)
            if r: return None
            return w ^ v, U0
        ma = mb = mc = va = vb = vc = patch = patch_b = co = 0
        free = F_f8
        for g in GG:
            g &= mask
            if not g: continue
            first = g & -g
            if g == first: free |= g; continue
            u, v, w = [g & (q ^ -bool(q & first)) for q in (ax, bx, z)]
            if not u and not v:
                if w: return None
                free |= first; continue
            cases = [(i, j) for i in (0, 1) for j in (0, 1) if (u & v) ^ (-i & v) ^ (-j & u) == w]
            if not cases: return None
            i, j = rng.choice(cases)
            if u and not v:
                mb |= first; vb |= first & -j
                if j: patch |= first
                else: mc |= first
            elif v and not u:
                ma |= first; va |= first & -i
                if i: patch_b |= first
                else: mc |= first
            else:
                ma |= first; va |= first & -i; mb |= first; vb |= first & -j
                mc |= first; vc |= first & -(i & j)
            if i: va ^= u
            if j: vb ^= v
            co |= g ^ first
        ka = split(ax, ma | co, va); kb = split(bx, mb | co, vb)
        if not ka or not kb: return None
        ax, Ka = ka; bx, Kb = kb
        return ax, bx, z, Ka, Kb, mc, vc, free, patch, patch_b

    def run_tight_one(args):
        exe_path, ca, cb, cc, ka, kb, kc, free, patch, lenU, seed_i, U_snap = args
        header = f"{len(ka)} {len(kb)} {len(kc)} {lenU} {seed_i}\n"
        vecs = [ca, cb, cc, free, patch] + ka + kb + kc + U_snap
        p = subprocess.run([exe_path], input=header + "\n".join(map(ws, vecs)) + "\n", text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:]))
        return None

    def run_cover_isd(U_c, T_c, sd):
        inp = f"{nr} {len(U_c)} {len(T_c)} {len(U_c)} {sd}\n" + "\n".join(map(ws, U_c + T_c + U_c)) + "\n"
        p = subprocess.run([str(SCR / "cover_isd.exe"), "20000"], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:]))
        p = subprocess.run([str(SCR / "cover.exe")], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:]))
        return None

    rng_s = random.Random(20261224 + 5555)
    bt_left = 10; bad_acts = set()
    log(f"Stage 3A starting at len(U)={len(U)}/{len(T)}...")
    while len(U) < len(T):
        ts = time.time()
        J, K, V = setup(U, T)
        if len(U) >= len(T) - 7:
            hit = run_cover_isd(U, T, rng_s.getrandbits(31))
            if hit:
                a, b = hit; pv = a & b
                assert not red(bs(U), a)[0] and not red(bs(U), b)[0] and red(bs(U), pv)[0] and not red(bs(T), pv)[0]
                U.append(pv); pre_pairs.append([a, b])
                log(f"  Stage 3A {len(U)}/{len(T)} (cover_isd, {time.time()-ts:.2f}s)")
                continue
        nJ = len(J); multi = sum(len(v) > 1 for v in pa.values())
        fixed_r = [r for r in range(n_f8, nr) if len(pa[r]) == 1]
        multi_r = [r for r in range(n_f8, nr) if len(pa[r]) > 1]
        all_j = [apply(J, m) for m in range(1, 1 << nJ)] if nJ <= 6 else [apply(J, m) for m in rng_s.sample(range(1, 1 << nJ), 120)]
        all_d = [diff(v) for v in all_j]
        pairs_j = sorted([(sum(bool(g & (all_d[i] | all_d[j])) for g in GG), i, j) for i in range(len(all_j)) for j in range(i + 1, len(all_j))])
        cands_tight = []
        mask_f = F_f8 | sum(1 << r for r in fixed_r)
        for _, ii, jj in pairs_j[:180]:
            ax, bx = all_j[ii], all_j[jj]; u_d, v_d = all_d[ii], all_d[jj]
            B_loc = {}; disc = []
            for g in GG:
                add(B_loc, g & u_d); add(B_loc, g & v_d)
            for v in V:
                r_v, m_v = add(B_loc, diff(v), v)
                if not r_v: disc.append(m_v)
            res_r, c0 = red(B_loc, u_d & v_d)
            if res_r: continue
            R_only = [v for v in T if not diff(v)]
            for _ in range(8):
                sub = rng_s.randrange(1 << len(disc)) if disc else 0
                c = c0 ^ apply(disc, sub)
                ec = exact_class(ax, bx, c, full_mask, K, rng_s)
                if not ec: continue
                ca, cb, cc, Ka, Kb, mc, vc, free, patch, patch_b = ec
                if patch_b: ca, cb, Ka, Kb, patch, patch_b = cb, ca, Kb, Ka, patch_b, patch
                if patch_b: continue
                # Solve Kc in R_only
                Br = {}; Kc = []
                for t in R_only:
                    r_t, m_t = add(Br, t & mc, t)
                    if not r_t: Kc.append(m_t)
                r_c, m_c = red(Br, (cc ^ vc) & mc)
                if r_c: continue
                cc ^= m_c
                if not red(bs(U), cc)[0] and all(not red(bs(U), x)[0] for x in Kc): continue
                k0 = len(Ka) - patch.bit_count()
                sc = k0 + len(Kb) + len(Kc) - free.bit_count()
                cands_tight.append((sc, ca, cb, cc, Ka, Kb, Kc, free, patch))
        cands_tight.sort(key=lambda z: -z[0])
        hit = None
        if cands_tight:
            jobs = [(str(M_WORK / "tight_joint.exe"), ca, cb, cc, Ka, Kb, Kc, free, patch, len(U), rng_s.getrandbits(31), list(U))
                    for sc, ca, cb, cc, Ka, Kb, Kc, free, patch in cands_tight[:240]]
            with ThreadPoolExecutor(max_workers=12) as ex:
                futs = [ex.submit(run_tight_one, jb) for jb in jobs]
                for fut in as_completed(futs):
                    r = fut.result()
                    if r is not None:
                        hit = r; ex.shutdown(wait=False, cancel_futures=True); break
        if hit is None:
            hit = run_cover_isd(U, T, rng_s.getrandbits(31))
        if hit is None:
            if bt_left > 0 and len(pre_pairs) > 2:
                bt_left -= 1; U.pop(); pre_pairs.pop()
                log(f"  Backtrack at len(U)={len(U)} (bt_left={bt_left})")
                continue
            raise RuntimeError(f"Stage 3A stalled at {len(U)}/{len(T)}")
        a, b = hit; pv = a & b
        assert not red(bs(U), a)[0] and not red(bs(U), b)[0] and red(bs(U), pv)[0] and not red(bs(T), pv)[0]
        U.append(pv); pre_pairs.append([a, b])
        log(f"  Stage 3A {len(U)}/{len(T)} ({time.time()-ts:.2f}s, |J|={nJ}, |K|={len(K)}, best_sc={cands_tight[0][0] if cands_tight else -99})")

    s3a_file.write_text(json.dumps({
        "U": U, "pre_pairs": pre_pairs, "H_cur": H_cur,
        "hu_cur": hu_cur, "hv_cur": hv_cur, "cH_cur": cH_cur, "T": T
    }))
    log(f"*** STEP 3A COMPLETE: len(U)={len(U)}/{len(T)}!! ***")

# ============ STEP 4: STAGE 3B (Stern-ISD) + EMIT 223.000 PAID @ 128Q KMB!! ============
log("STEP 4: Solving Stage 3B (Stern-ISD) with EXACT 128Q peak_G <= 94...")
H_b = []; BH = {}
for v in H_cur:
    if red(BH, v)[0]: add(BH, v, 1 << len(H_b)); H_b.append(v)
x_l = addresses[4]; y_l = addresses[5] ^ p2_1219; z_l = addresses[6] ^ p3_1219
L7 = [x_l, y_l, z_l, x_l & y_l, x_l & z_l, y_l & z_l, x_l & y_l & z_l]
BG = {}
for idx, v in enumerate([lift(vh) for vh in H_b] + L7): add(BG, v, 1 << idx)
def to_g(v1219): r, c = red(BG, v1219); assert r == 0; return c
def from_g_H(c): return apply(H_b, c & ((1 << dimH) - 1))
def intersect_g(S1, S2): return orth(orth(S1, dimH + 7) + orth(S2, dimH + 7), dimH + 7)
def pure_H_of_LG(LG_list):
    B_top = {}; res = []
    for idx, c in enumerate(LG_list):
        top = c >> dimH
        if top == 0: res.append(from_g_H(c))
        else:
            r, cm = red(B_top, top, 1 << idx, add=True)
            if r == 0: res.append(from_g_H(apply(LG_list, cm)))
    return res

fix17_g = [to_g(v) for v in fix17_1219]
fix12_g = fix17_g[:9] + fix17_g[14:]; tag_g = fix17_g[9:14]
L7g = [to_g(v) for v in L7]; p1g, p2g, p3g = to_g(p1_1219), to_g(p2_1219), to_g(p3_1219)
low_loc = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
um_g = [to_g(lift(hu_cur[i]) ^ low_loc[gates[i][0]]) for i in range(94)]
vm_g = [to_g(lift(hv_cur[i]) ^ low_loc[gates[i][1]]) for i in range(94)]
controls = lambda gs: [w for i in gs for w in (um_g[i], vm_g[i])]
cut = 94 - N_TAIL_KEEP
mid_g = [g for g in range(MIN_M0, 94) if g not in set(tail38)]

rng_ord = random.Random(20261224 + 313)
ord_full = None
for z_i in range(60):
    mg = list(mid_g)
    if z_i > 0: rng_ord.shuffle(mg)
    ord_cand = list(range(MIN_M0)) + mg + list(tail38)
    hi0 = fix12_g + [to_g(lift(v)) for v in U]
    K_g = fix12_g + [p1g, p2g, p3g]
    need0 = K_g + L7g[3:] + controls(ord_cand[:cut])
    shared = intersect_g(hi0, need0)
    base = complete(fix12_g, K_g + shared)
    rec_idx = None
    for ri in itertools.combinations(range(5), N_RESTORE):
        gn = [tag_g[i] for i in ri]
        if len(bs(base + gn)) == len(base) + len(gn): rec_idx = ri; gone = gn; break
    if rec_idx is None: continue
    keep = complete(base + gone, hi0); keep = base + keep[len(base) + len(gone):]
    LG = keep + L7g[3:]
    if len(LG) > 94: continue
    prot_g = [p2g]
    def do_ret_sim(L, rl):
        if len(rl) < N_TAIL_KEEP: return L
        nd = list(fix17_g) + prot_g + controls(rl)
        nL = complete(fix12_g, intersect_g(L, nd))
        while len(rl) > N_TAIL_KEEP and len(nL) < min(92, len(L)):
            nL.append(next(w for w in L if red(bs(nL), w)[0]))
        return nL
    LG = do_ret_sim(LG, ord_cand[MIN_M0:])
    ok_s = True
    for ik in range(MIN_M0, cut):
        gi = ord_cand[ik]
        BL = bs(LG); ag = [v for v in (um_g[gi], vm_g[gi]) if add(BL, v)[0]]
        if len(LG) + len(ag) > 94: ok_s = False; break
        LG = do_ret_sim(LG + ag, ord_cand[ik + 1:])
    if ok_s and len(LG) + len(gone) <= 94:
        ord_full = ord_cand
        log(f"  Stream order PASS on z_i={z_i}: first={len(keep)+4}, end_mid={len(LG)}, cut_tot={len(LG)+len(gone)} <= 94!!")
        break
assert ord_full is not None

# Run actual Stage 3B stream synthesis!
A_H = list(U)
hi0 = fix12_g + [to_g(lift(v)) for v in A_H]
K_g = fix12_g + [p1g, p2g, p3g]
need0 = K_g + L7g[3:] + controls(ord_full[:cut])
shared = intersect_g(hi0, need0)
base = complete(fix12_g, K_g + shared)
for ri in itertools.combinations(range(5), N_RESTORE):
    gn = [tag_g[i] for i in ri]
    if len(bs(base + gn)) == len(base) + len(gn): gone = gn; break
keep = complete(base + gone, hi0); keep = base + keep[len(base) + len(gone):]
LG = keep + L7g[3:]
prot_g = [p2g]
def do_ret(L, rl):
    if len(rl) < N_TAIL_KEEP: return L
    nd = list(fix17_g) + prot_g + controls(rl)
    nL = complete(fix12_g, intersect_g(L, nd))
    while len(rl) > N_TAIL_KEEP and len(nL) < min(92, len(L)):
        nL.append(next(w for w in L if red(bs(nL), w)[0]))
    return nL
LG = do_ret(LG, ord_full[MIN_M0:])
stream_pairs = []
for ik in range(MIN_M0, cut):
    gi = ord_full[ik]
    BL = bs(LG); ag = [v for v in (um_g[gi], vm_g[gi]) if add(BL, v)[0]]
    if ag:
        Target_G = list(LG) + ag
        Target_H = pure_H_of_LG(Target_G)
        before = len(LG)
        prescribed = complete(A_H, Target_H)[len(A_H):]
        assert len(prescribed) == len(ag)
        while len(LG) < len(Target_G):
            LH_cur = pure_H_of_LG(LG)
            inp = f"{nr} {len(LH_cur)} {len(Target_H)} {len(A_H)} {42000 + ik * 97 + len(LG)}\n" + "\n".join(map(ws, LH_cur + Target_H + A_H)) + "\n"
            p = subprocess.run([str(SCR / "cover_isd.exe"), "20000"], input=inp, text=True, capture_output=True)
            if p.returncode != 0:
                p = subprocess.run([str(SCR / "cover.exe")], input=inp, text=True, capture_output=True)
            assert p.returncode == 0
            r = [int(t, 16) for t in p.stdout.split()]
            vx = sum(w << (64 * i) for i, w in enumerate(r[:4]))
            vy = sum(w << (64 * i) for i, w in enumerate(r[4:]))
            vp = vx & vy
            assert not red(bs(LH_cur), vx)[0] and not red(bs(LH_cur), vy)[0] and red(bs(A_H), vp)[0]
            LG.append(to_g(lift(vp))); A_H.append(vp); stream_pairs.append([vx, vy])
        LG = LG[:before] + [to_g(lift(va)) for va in prescribed]
    LG = do_ret(LG, ord_full[ik + 1:])
assert len(A_H) == dimH
log(f"*** STEP 4 STAGE 3B COMPLETE: {len(stream_pairs)} stream pairs, len(A_H)={len(A_H)}/{dimH}!! ***")

replay_path = WORK / "angle_k_0_h131_223_replay.json"
cert = dict(
    bank=0, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH, gates=gates, coeff_L=coeff_L,
    hu_199=hu_cur, hv_199=hv_cur, coeff_H_199=cH_cur, H_199=H_cur, U81_199=U_nr, U144_gates=D_new['U144_gates'],
    p1_199=p1_nr, p2_199=p2_nr, p3_199=p3_nr, fix14_199=fix14_nr,
    first_gates=first_gates, min_m0=MIN_M0, p1_mask=0, p1_fix14_mask=0, p1_is_a10=True,
    n_tail_keep=N_TAIL_KEEP, n_restore=N_RESTORE, keep_p1=True, protect=[p2_1219],
    ord_full=ord_full, stage3=pre_pairs, stream=stream_pairs
)
replay_path.write_text(json.dumps(cert))
out_kmb = WORK / "angle_k_0.kmb"
log(f"Saved replay cert: {replay_path} -> emitting KMB via emit_b0_h130.py...")
env = os.environ.copy()
env["PYTHONPATH"] = f"{REPO / 'research/chemistry-dual-phase-20261224/research_h130'};{REPO / 'research/chemistry-dual-phase-20261224/solver'}"
subprocess.run([sys.executable, "-u", str(M_WORK / "emit_b0_h130.py"), str(replay_path), str(out_kmb)], env=env, check=True)
log(f"*** VICTORY!! BANK 0 H131 223.000 PAID @ 128Q EMITTED & VERIFIED: {out_kmb} ***")
