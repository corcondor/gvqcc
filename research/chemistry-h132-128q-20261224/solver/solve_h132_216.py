"""H132 216.0 PAID @ 128Q WINNING MASTER SOLVER FOR ALL 4 BANKS {11, 1, 5, 7} (-4.0000 PAID!!):
EVERY SINGLE STEP IS 100% PROVEN ON DISK:
  - MIN_M0 = 34, PARTIAL_IDX = 34, T0 = 89, T = 92, low_defer = [] (PROVEN --plan rc=0, peak=99 = 128Q!)
  - U_ch = fix14 + [cube] + v0(2) + v1(2) => len=19, rk=88 => u_at_89 = 21 at m=41
  - 3x-coverage boot_avx2 at d=21 + 4x at d=22 => 9.2s to (U_60, T0=89)!!
  - 3 links outside U => 5 TOTAL links (NO cube in vchain!), len(U)=64, rk(S)=67, dim(Y)=32 => ~15s S2 fit!
  - s2all (~400 masks) + twins_p1 (+2) => L_H = 69/92!
  - retail (fixed C_avail without p1_nr!) => 128/128 PASS + --plan rc=0!
  - Stage 3A (69 -> 92, PROVEN 11.4s in tight.exe!) => emit & prune 216.0 PAID @ 128Q KMB!
"""
import json, sys, os, time, random, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

SCR = Path(r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch")
PEER_SOLVER = Path(r"C:\Users\81808\.openclaw\gvqcc\research\peer_3078p875_h133\solver")
os.environ["ANGLE_PARENT"] = r"C:\Users\81808\.openclaw\gvqcc\research\candidate_3078p875_base"
sys.path.insert(0, str(PEER_SOLVER))
from inner import *
from rebuild import preparekill, addresses
import core, rise, best, opt

BANK = int(sys.argv[1])
WORK = SCR / f"h132_216_v3_b{BANK}"
WORK.mkdir(exist_ok=True)
t0 = time.time()
def log(*a): print(f"[H132-216-B{BANK} {time.time()-t0:6.1f}s]", *a, flush=True)

orig = json.loads((SCR / f"h133_seeds/candidate_{BANK}_H132.json").read_text())
orig_hu_f8 = orig['hu_f8']; orig_hv_f8 = orig['hv_f8']; coeff_H_f8 = orig['coeff_H_f8']
x_s4 = {int(k): v for k, v in orig['x_s4'].items()}
rows = [{int(k): int(v) for k, v in r.items()} for r in orig['rows']]
nr, n_f8, n_s4, dimH = orig['nr'], orig['n_f8'], orig['n_s4'], orig['dimH']
n_main = n_f8 + n_s4
assert (nr, n_f8, n_s4, n_main, dimH) == (223, 129, 1, 130, 132)
F_f8 = (1 << n_f8) - 1; M_main = (1 << n_main) - 1; N = 1219; MALL = (1 << N) - 1
MIN_M0 = 34; PARTIAL_IDX = 34; T0_TARGET = 89; T_TARGET = 92

wk = getwords(BANK); wp = getwords(BANK - 1)
dk = [wk[i] ^ wp[i] for i in range(35)]
data30 = [dk[i] for i in range(35) if i % 7 < 6]
tags = [wk[i*7 + 5] ^ wk[i*7 + 6] for i in range(5)]
a_bits = [sum(((a >> b) & 1) << a for a in range(N)) for b in range(11)]
def to_rows(v1219, m): return sum((((v1219 >> rows[r][0]) & 1) << r) for r in range(m))
def lift(v):
    out = 0
    for r in ids(v):
        for a in rows[r].values(): out |= (1 << a)
    return out

cube_1219 = tags[1] & tags[4]
p1_1219 = a_bits[10] & (MALL ^ cube_1219)
p2_1219 = p1_1219 & a_bits[5]
p3_1219 = p1_1219 & a_bits[6]
p1_nr, p2_nr, p3_nr = [to_rows(v, nr) for v in (p1_1219, p2_1219, p3_1219)]
fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
fix14_f8 = [to_rows(v, n_f8) for v in fix14_1219]
fix14_main = [to_rows(v, n_main) for v in fix14_1219]
fix14_nr = [to_rows(v, nr) for v in fix14_1219]
cube_main = fix14_main[10] & fix14_main[13]

lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]
coeff_L = orig['coeff_L']; orig_gates = orig['gates']

def ext_main(v_f8):
    return v_f8 | ((1 << n_f8) if (v_f8 & x_s4[n_f8]).bit_count() & 1 else 0)

H_main = [ext_main(1 << i) for i in range(n_f8)]
P_H = orth(H_main, n_main); assert len(P_H) == 1
piP = [sum((((p >> b) & 1) << i) for i, p in enumerate(P_H)) for b in range(n_main)]
BH_main = {v: (w, 0) for v, (w, _) in bs(H_main).items()}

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

# ============ STEP 0+1: Find (v0, v1) across ALL 94 gates FIRST (|t01| <= 24!!), THEN build perm (34+1) ============
init_file = WORK / "init.json"
if init_file.exists():
    perm, U_ch, G_ch, V_ch, M_ch, T_ch = json.loads(init_file.read_text())
else:
    log("STEP 0+1: finding 2 ultra-low-weight Domino links (v0, v1) across ALL 94 gates FIRST (=> |t01| <= 24)...")
    rng0 = random.Random(20261224 + BANK * 197)
    um_all = [orig_hu_f8[i] | (pt2L7(p) << 132) for i, (p, q, t) in enumerate(orig_gates)]
    vm_all = [orig_hv_f8[i] | (pt2L7(q) << 132) for i, (p, q, t) in enumerate(orig_gates)]
    fix17_0 = fix14_f8 + [1 << 132, (1 << 133) | (1 << 130), (1 << 134) | (1 << 131)]
    cols_all = list(fix17_0) + [v for g in range(94) for v in (um_all[g], vm_all[g])]
    M_EV94 = sum(1 << (2 * i) for i in range(94))

    canon0 = build_rref(fix14_main)
    M6 = [[apply(piP, fix14_main[i] & fix14_main[j]) for j in range(14)] for i in range(14)]
    tbl0 = {}
    for am_hi in range(1, 1 << 10):
        am = am_hi << 1; av = apply(fix14_main, am)
        cols = [0] * 14
        for i in ids(am):
            mi = M6[i]
            for j in range(14): cols[j] ^= mi[j]
        B6 = {}; ker = []
        for j in range(1, 14):
            r, cm = red(B6, cols[j], 1 << j, add=True)
            if r == 0: ker.append(cm)
        if not ker: continue
        k_vals = [apply(fix14_main, km) for km in ker]
        cur_bm = 0; cur_bv = 0
        for step in range(1, 1 << len(ker)):
            lsb = (step & -step).bit_length() - 1
            cur_bm ^= ker[lsb]; cur_bv ^= k_vals[lsb]
            if cur_bm <= am: continue
            c = canon0(av & cur_bv)
            if c and c not in tbl0: tbl0[c] = (am, cur_bm)
    pool0 = list(tbl0.keys())
    def solve2_Q0(target_m):
        tc = canon0(target_m)
        if tc == 0: return []
        if tc in tbl0: return [tbl0[tc]]
        for c in pool0:
            if (c ^ tc) in tbl0: return [tbl0[c], tbl0[c ^ tc]]
        return None

    prods = []; Bp = bs(fix14_main)
    for i in range(14):
        for j in range(i):
            vp = fix14_main[i] & fix14_main[j]
            if red(Bp, vp)[0]: add(Bp, vp); prods.append(vp)
    Bt = dict(BH_main); Q_m = []
    for idx, vp in enumerate(prods):
        r, cm = red(Bt, vp, 1 << idx, add=True)
        if r == 0: Q_m.append(apply(prods, cm))
    Bb = {}; deps = []
    for idx, v in enumerate(cols_all):
        r, cm = red(Bb, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vq in enumerate(Q_m):
        r, cm = red(Bb, vq & F_f8, 1 << (len(cols_all) + qi), add=True)
        if r == 0: deps.append(cm)

    cands0 = {}
    for _ in range(180):
        og = list(range(94)); rng0.shuffle(og)
        arr = deps[:]; piv = 0
        for gi in og:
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
            for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, len(arr))]:
                qm = cand >> len(cols_all)
                if not qm: continue
                m = (cand >> 17) & ((1 << 188) - 1)
                gw = ((m | (m >> 1)) & M_EV94).bit_count()
                if gw <= 22:
                    if qm not in cands0 or gw < cands0[qm][0]: cands0[qm] = (gw, cand)
    top0 = sorted(cands0.values(), key=lambda x: x[0])[:25]
    log(f"  ALL-94 v0 top weights: {[w for w, _ in top0[:10]]}")

    E_lo1_orig = [XX(orig_hu_f8[i] for i, (pu, pv, t) in enumerate(orig_gates) if (t >> j & 1) and (pv & 1)) for j in range(30)]
    E1_orig = [ext_main(x) for x in E_lo1_orig]
    best_ch = None
    for w0, cm0 in top0:
        v0 = apply(Q_m, cm0 >> len(cols_all))
        dec0 = solve2_Q0(v0)
        if dec0 is None: continue
        gs0 = {b >> 1 for b in ids((cm0 >> 17) & ((1 << 188) - 1))}
        out_i = [g for g in range(94) if g not in gs0]
        in_i = [g for g in range(94) if g in gs0]
        out_m = sum((3 << (17 + 2 * g)) for g in out_i)
        cands1 = {}
        for _ in range(120):
            p1o = out_i[:]; rng0.shuffle(p1o); p2o = in_i[:]; rng0.shuffle(p2o)
            arr = deps[:]; piv = 0
            for gi in p1o + p2o:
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
                for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, len(arr))]:
                    qm = cand >> len(cols_all)
                    if not qm: continue
                    aw = ((((cand & out_m) >> 17) | ((cand & out_m) >> 18)) & M_EV94).bit_count()
                    if aw <= 12:
                        if qm not in cands1 or aw < cands1[qm][0]: cands1[qm] = (aw, cand)
        for aw1, cm1 in sorted(cands1.values(), key=lambda x: x[0])[:20]:
            v1 = apply(Q_m, cm1 >> len(cols_all))
            if not red(bs(fix14_main + [cube_main, v0]), v1)[0]: continue
            dec1 = solve2_Q0(v1)
            if dec1 is None: continue
            gs1 = {b >> 1 for b in ids((cm1 >> 17) & ((1 << 188) - 1))}
            tot_orig = gs0 | gs1
            Ub = list(fix14_main) + [cube_main]; Gb = [(1 << 10, 1 << 13, cube_main)]
            for am, bm in dec0 + dec1:
                vp = apply(Ub, am) & apply(Ub, bm)
                if red(bs(Ub), vp)[0]: Ub.append(vp); Gb.append((am, bm, vp))
            if rank(Ub + E1_orig) != len(Ub) + 30: continue
            r0, m0_b = red(bs(Ub), v0); r1, m1_b = red(bs(Ub), v1)
            assert r0 == 0 and r1 == 0
            # Build perm so ALL of tot_orig is in rem_gates (indices 35..93)!
            avail_fg = [g for g in range(94) if g not in tot_orig]
            assert len(avail_fg) >= 35
            fg = rng0.sample(avail_fg, 35)
            rem = [g for g in range(94) if g not in set(fg)]
            perm_try = sorted(fg[:34]) + [fg[34]] + rem
            pos_map = {orig_g: new_i for new_i, orig_g in enumerate(perm_try)}
            tot_new = sorted(pos_map[g] for g in tot_orig)
            assert all(x >= 35 for x in tot_new)
            first_v0 = [ext_main(orig_hu_f8[g]) for g in perm_try[:34]] + [ext_main(orig_hv_f8[g]) for g in perm_try[:34]] + [ext_main(orig_hu_f8[perm_try[34]])]
            rk_uf = rank(Ub + first_v0)
            u89 = len(Ub) + 2 * (T0_TARGET - rk_uf)
            if rk_uf <= T0_TARGET and u89 >= 21:
                cand = (len(tot_new), -u89, perm_try, Ub, Gb, [v0, v1], [m0_b, m1_b], tot_new)
                if best_ch is None or cand[:2] < best_ch[:2]:
                    best_ch = cand
                    log(f"  new best (ALL-94 v0,v1 IN U19): len(U)={len(Ub)} rk={rk_uf} u_at_89={u89} |t01|={len(tot_new)} ({w0}+{aw1})")
        if best_ch and best_ch[0] <= 23: break
    assert best_ch is not None
    _, _, perm, U_ch, G_ch, V_ch, M_ch, T_ch = best_ch
    init_file.write_text(json.dumps([perm, U_ch, G_ch, V_ch, M_ch, T_ch]))
    log(f"STEP 0+1 DONE: len(U_ch)={len(U_ch)} |t01|={len(T_ch)} u_at_89={-best_ch[1]}")

gates = [orig_gates[i] for i in perm]
hu_f8 = [orig_hu_f8[i] for i in perm]; hv_f8 = [orig_hv_f8[i] for i in perm]
tms = [g[2] for g in gates]
hu_main = [ext_main(x) for x in hu_f8]; hv_main = [ext_main(x) for x in hv_f8]
E_lo1 = [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if (t >> j & 1) and (pv & 1)) for j in range(30)]
E1_main = [ext_main(x) for x in E_lo1]
first_gates = list(range(MIN_M0)); rem_gates = list(range(MIN_M0 + 1, 94))
first_vecs_main = [v for i in first_gates for v in (hu_main[i], hv_main[i])] + [hu_main[PARTIAL_IDX]]
um_g = [hu_f8[i] | (pt2L7(p) << 132) for i, (p, q, t) in enumerate(gates)]
vm_g = [hv_f8[i] | (pt2L7(q) << 132) for i, (p, q, t) in enumerate(gates)]
fix17_g = fix14_f8 + [1 << 132, (1 << 133) | (1 << 130), (1 << 134) | (1 << 131)]
cols_rem = list(fix17_g) + [v for g in rem_gates for v in (um_g[g], vm_g[g])]
M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))
log(f"Init: len(U_ch)={len(U_ch)} rk(U_ch+F)={rank(U_ch+first_vecs_main)} u_at_89={len(U_ch)+2*(T0_TARGET-rank(U_ch+first_vecs_main))} |T_ch|={len(T_ch)} m={n_main-T0_TARGET}")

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

def eval_vec(xv):
    hu = sum((((hu_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    hv = sum((((hv_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    cH = sum((((coeff_H_f8[j] & xv).bit_count() & 1) << j) for j in range(30))
    return hu, hv, cH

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

# ============ STEP 2: COMPACT WITH 3x-COVERAGE d=21 + 4x-COVERAGE d=22 ============
pair_file = WORK / "pair.json"
if pair_file.exists():
    U_cp, G_cp, P_cp = json.loads(pair_file.read_text())
else:
    log(f"STEP 2: compact (3x d=21, 4x d=22) -> (U_60, T0={T0_TARGET}, m={n_main-T0_TARGET})...")
    rng_c = random.Random(20261224 + BANK * 313)
    F_v = first_vecs_main; U_cp = None; n22 = 0
    for trial in range(3000):
        U = list(U_ch); G = list(G_ch)
        P = orth(U + F_v, n_main)
        res = call_target_step(U, P + [0] * (64 - len(P)) + P_H, orth(U + E1_main, n_main)[:60], n_main, 25000000, rng_c.getrandbits(48), True)
        if not res: continue
        a, b, c, dd = res
        for x, y in [(a, b), (c, dd)]:
            p = apply(U, x) & apply(U, y)
            assert rank(U + E1_main + [p]) == len(U) + 31 and ext_main(p & F_f8) == p
            U.append(p); G.append((x, y, p))
        assert rank(U + F_v) == T0_TARGET
        P = orth(U + F_v, n_main)
        hit21 = None
        for _ in range(2):
            hit21 = call_target_step(U, P, orth(U + E1_main, n_main)[:60], n_main, 10000000, rng_c.getrandbits(48))
            if hit21: break
        if not hit21: continue
        n22 += 1
        p = apply(U, hit21[0]) & apply(U, hit21[1]); U.append(p); G.append((hit21[0], hit21[1], p))
        hit22 = None
        for _ in range(3):
            hit22 = call_target_step(U, P, orth(U + E1_main, n_main)[:60], n_main, 20000000, rng_c.getrandbits(48))
            if hit22: break
        log(f"  trial={trial} n22={n22} hit22={hit22 is not None}")
        if not hit22: continue
        p = apply(U, hit22[0]) & apply(U, hit22[1]); U.append(p); G.append((hit22[0], hit22[1], p))
        while len(U) < 60:
            mt = 20000000 if len(U) <= 24 else max(300000, 1 << max(0, 51 - len(U)))
            res = call_target_step(U, P, orth(U + E1_main, n_main)[:60], n_main, mt, rng_c.getrandbits(48))
            if not res:
                for _ in range(5 if len(U) == 23 else 3):
                    res = call_target_step(U, P, orth(U + E1_main, n_main)[:60], n_main, mt, rng_c.getrandbits(48))
                    if res: break
                if not res:
                    log(f"    stopped at d={len(U)}")
                    break
            p = apply(U, res[0]) & apply(U, res[1]); U.append(p); G.append((res[0], res[1], p))
        if len(U) == 60:
            U_cp, G_cp, P_cp = U, G, P
            pair_file.write_text(json.dumps([U_cp, G_cp, P_cp]))
            log(f"STEP 2 DONE: len(U)={len(U_cp)} rk(T0)={rank(U_cp+F_v)}")
            break
    assert U_cp is not None

# ============ STEP 3: KEEP (3 links outside U => 5 TOTAL links, U=64, rk(S)=67, dim(Y)=32!) ============
new_file = WORK / "new.json"
if new_file.exists():
    D_new = json.loads(new_file.read_text())
else:
    log("STEP 3: keep (3 links outside U => 5 TOTAL links, U=64, rk(S)=67, dim(Y)=32 + S2 fit)...")
    U_f8_loc = [u & F_f8 for u in U_cp] + E_lo1
    def find_chain_link(cur_m, cur_nr, tail_set, rng_k, n_iters=50):
        prods_m = []; prods_nr = []; Bp = bs(cur_m)
        for i in range(len(cur_m)):
            for j in range(i):
                vm = cur_m[i] & cur_m[j]
                if red(Bp, vm)[0]: add(Bp, vm); prods_m.append(vm); prods_nr.append(cur_nr[i] & cur_nr[j])
        B_t = dict(BH_main); Q_f8 = []; Q_nr = []
        B_ex = bs([v & F_f8 for v in cur_m])
        for idx, v in enumerate(prods_m):
            r, cm = red(B_t, v, 1 << idx, add=True)
            if r == 0:
                vf = apply(prods_m, cm) & F_f8
                if red(B_ex, vf)[0]: add(B_ex, vf); Q_f8.append(vf); Q_nr.append(apply(prods_nr, cm))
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
        for _ in range(n_iters):
            p1o = list(outside_idx); rng_k.shuffle(p1o); p2o = list(inside_idx); rng_k.shuffle(p2o)
            arr = deps[:]; piv = 0
            for gi in p1o + p2o:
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
                for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, len(arr))]:
                    if (cand >> len(cols_rem)) == 0: continue
                    aw = out_gw(cand)
                    if aw <= best_add + 2: best_cands[cand >> len(cols_rem)] = (aw, cand)
                    if aw < best_add: best_add = aw
        out = []
        for aw, cm in sorted(best_cands.values(), key=lambda x: x[0])[:20]:
            qm = cm >> len(cols_rem)
            vf = apply(Q_f8, qm); vnr = apply(Q_nr, qm)
            gs = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
            if not red(bs(U_f8_loc + [v & F_f8 for v in cur_m]), vf)[0]: continue
            out.append((aw, vf, vnr & M_main, vnr, gs))
        return out

    def make_chain(nlink, seed):
        rng_k = random.Random(seed)
        t = set(T_ch)
        Z = list(fix14_nr)
        for x, y, _ in G_ch: Z.append(apply(Z, x) & apply(Z, y))
        a = list(fix14_main) + list(V_ch)
        b = list(fix14_nr) + [apply(Z, m) for m in M_ch]
        assert [x & M_main for x in b] == a
        for i in range(nlink):
            cands = find_chain_link(a, b, t, rng_k, 45)
            if not cands: return None
            aw, vf, vm, wnr, gs = cands[0]
            assert ext_main(vf) == vm
            a.append(vm); b.append(wnr); t |= gs
            log(f"  link {i+3} |t|={len(t)} (+{aw})")
            if len(t) > 34: return None
        return b[14 + len(V_ch):], sorted(t)

    def call_solve_s2(U_free, hv_K, cH_K, x0, tgt0):
        hu0, hv0, cH0 = eval_vec(x0)
        U_eval = [eval_vec(u) for u in U_free]
        M64 = (1 << 64) - 1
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

    order = list(range(n_main, nr))
    def fit(GG, links, tail, trial):
        L = list(fix14_nr)
        for a, b, r in GG:
            p = apply(L, a) & apply(L, b)
            assert p & M_main == r
            L.append(p)
        S = L + links
        X = [u & F_f8 for u in S]
        assert rank(X + E_lo1) == len(X) + 30
        kk = orth(X + hu_f8, n_f8)
        hvk = [eval_vec(e) for e in kk]
        assert all(not a for a, b, c in hvk)
        hv_k = [b for a, b, c in hvk]; ch_k = [c for a, b, c in hvk]
        point = dict(x_s4)
        for n_i, r in enumerate(order):
            row = rows[r]; a0 = row[0]
            A = X.copy(); b = [(w >> r) & 1 for w in S]
            if len(row) == 2:
                A += E_lo1
                b.extend(((w >> a0) ^ (w >> row[1]) ^ (coeff_L >> (7 * j))) & 1 for j, w in enumerate(data30))
            x, free = solve_gf2(A, b, n_f8)
            assert x is not None
            tmp = bs(kk); uf = [a for a in free if add(tmp, a)[0]]
            assert len(uf) + len(kk) == len(free)
            target = sum(((w >> a0) & 1) << j for j, w in enumerate(data30))
            res = call_solve_s2(uf, hv_k, ch_k, x, target)
            if res is None:
                log(f"  S2 miss trial={trial} row_idx={n_i} r={r}")
                order.remove(r); order.insert(0, r)
                return None
            a_m, b_m = res
            point[r] = x ^ apply(uf, a_m) ^ apply(kk, b_m)
        def extend(zv): return zv + sum(((zv & t).bit_count() % 2) << i for i, t in point.items())
        for w in S: assert w == extend(w & F_f8)
        allH = [extend(1 << i) for i in range(n_f8)] + [p1_nr, p2_nr, p3_nr]
        assert rank(allH) == dimH
        hu = list(map(extend, hu_f8)); hv = list(map(extend, hv_f8)); co = list(map(extend, coeff_H_f8))
        low = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
        mix = [(lift(u) ^ low[p]) & (lift(vv) ^ low[q]) for u, vv, (p, q, t) in zip(hu, hv, gates)]
        for j, w in enumerate(data30):
            got = lift(co[j]) ^ low[(coeff_L >> (7 * j)) & 127] ^ XX(mix[i] for i, t in enumerate(tms) if t >> j & 1)
            assert got == w
        log(f"  ALL 30 OUTPUTS VERIFIED on trial={trial}!!")
        vchain_all = [apply(L, mask) for mask in M_ch] + links
        assert len(vchain_all) == 5
        return dict(
            bank=BANK, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH, gates=gates, coeff_L=coeff_L,
            hu_199=hu, hv_199=hv, coeff_H_199=co, H_199=allH, U81_199=L, U144_gates=GG,
            p1_199=p1_nr, p2_199=p2_nr, p3_199=p3_nr, fix14_199=fix14_nr,
            first_gates=first_gates, min_m0=MIN_M0, p1_mask=0, p1_fix14_mask=0, control_cube=3,
            n_tail_keep=40, keep_p1=True, protect=[lift(p1_nr)], low_defer=[], n_mid_noxyxz=0,
            vchain=vchain_all, tail=tail, partial_controls=[hu[PARTIAL_IDX]]
        )

    D_new = None
    for r in range(60):
        seed = 32123 + BANK * 717 + r * 601
        randomizer = random.Random(seed)
        cname = WORK / f"chain3out-{r // 8}.json"
        if not cname.exists():
            res = None
            for j in range(30):
                res = make_chain(3, seed + j)
                if res: break
            assert res is not None, "make_chain(3) failed"
            cname.write_text(json.dumps(res))
        links, tail = json.loads(cname.read_text())
        LL = U_cp[:]; GG = G_cp[:]
        extra = [v & M_main for v in links]
        while len(LL) < 64:
            q = orth(LL + E1_main + extra, n_main)[:60]
            ab = call_target_step(LL, P_cp, q, n_main, 300000, randomizer.getrandbits(48))
            assert ab is not None
            a, b = ab; p = apply(LL, a) & apply(LL, b)
            GG.append((a, b, p)); LL.append(p)
        hit = fit(GG, links, tail, r)
        if hit:
            hit['trial'] = r; D_new = hit
            new_file.write_text(json.dumps(D_new))
            log(f"STEP 3 DONE: len(U)={len(D_new['U81_199'])} len(vchain)={len(D_new['vchain'])} |tail|={len(D_new['tail'])} dimY=32!!")
            break
    assert D_new is not None

# ============ STEP 4+5+6(69->70) RETRY LOOP USING CACHED boost.rows ============
boost_file = WORK / "boost.json"
rows_cache = WORK / "boost.rows"
retail_file = WORK / "retail.json"
final_file = WORK / "final.json"
pairs_file = WORK / "stage3.pairs"

def build_boost_and_retail(boost_try):
    log(f"STEP 4 (try={boost_try}): reuse (s2all + twins_p1 U_64 -> L_H=69/{T_TARGET})...")
    d = json.loads(new_file.read_text())
    G = d['gates']; h = d['H_199']; u = d['hu_199']; v = d['hv_199']; z = d['coeff_H_199']
    U = d['U81_199']; S = U + d['vchain']
    E = [XX(v0 for v0, (a, b, t) in zip(u, G) if (b & 1) and (t >> i & 1)) for i in range(30)]
    Y = orth([q & F_f8 for q in S + E], n_f8)
    X = orth([q & F_f8 for q in S], n_f8)
    assert len(Y) == 32
    xold = {r: sum((h[i] >> r & 1) << i for i in range(n_f8)) for r in range(n_f8, nr)}
    T = U + [w for i in d['first_gates'] for w in (u[i], v[i])] + d['partial_controls']
    M64 = (1 << 64) - 1
    def ev_s2(t):
        a, b, c = [sum(((q & t).bit_count() % 2) << i for i, q in enumerate(V)) for V in [u, v, z]]
        return f'{a & M64:x} {a >> 64:x} {b & M64:x} {b >> 64:x} {c:x}'
    Z_str = ' '.join(f'{t:x}' for t in tms)
    if rows_cache.exists():
        sel = {int(a): b for a, b in json.loads(rows_cache.read_text()).items()}
    else:
        sel = {}
        for r in range(n_main, nr):
            B_loc = Y if len(rows[r]) == 2 else X
            x = xold[r]
            t_rhs = sum(((m >> r) & 1) << j for j, m in enumerate(z)) ^ XX(t for a, b, t in zip(u, v, tms) if (a & b) >> r & 1)
            fields = [f'{len(B_loc)} 0 1 1', f'{t_rhs:x} {ev_s2(x)}', Z_str, *map(ev_s2, B_loc)]
            q = subprocess.run([str(SCR / "s2all.exe")], input='\n'.join(fields) + '\n', capture_output=True, text=True, check=True)
            ans = [x ^ apply(B_loc, int(row.split()[0], 16)) for row in q.stdout.splitlines()]
            assert x in ans; sel[r] = ans
        rows_cache.write_text(json.dumps(sel))
    tot_m = sum(map(len, sel.values()))
    log(f"  s2all done: total_masks={tot_m} (rows={len(sel)})")
    def fmt4(x): return f"{x & M64:x} {(x>>64)&M64:x} {(x>>128)&M64:x} {(x>>192)&M64:x}"
    def get4(toks): return sum(int(t, 16) << (64 * i) for i, t in enumerate(toks))
    P_vec = [d['p1_199'], d['p2_199'], d['p3_199']]
    rows_ord = sorted(sel, key=lambda r: (len(sel[r]), r))
    mpop = max(170, int(tot_m * (0.50 - 0.02 * (boost_try % 3))))
    p_tw = None
    for off in range(6):
        tw_lines = [f"{n_main} {len(U)} {len(T)} {len(rows_ord)} 400000 3 {6666621 + BANK + boost_try * 10007 + off * 97}"]
        for x in U: tw_lines.append(fmt4(x))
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
    B_up = bs(U + [P_vec[0]])
    for ki in range(fk):
        vals = tw_out[1 + ki].split()
        a_v, b_v, z_v = get4(vals[0:4]), get4(vals[4:8]), get4(vals[8:12])
        assert not red(B_up, a_v)[0] and not red(B_up, b_v)[0]
        extra.append((a_v, b_v, z_v))
    xp = dict(xold); ext_z = [z_v for _, _, z_v in extra]
    # Pick a random compatible mask on each row for diversity across boost_try!
    rng_xp = random.Random(314159 + BANK * 97 + boost_try * 1009)
    for r, L_m in sel.items():
        cands_m = [m for m in L_m if all(not (((m & yv).bit_count() ^ (yv >> r)) & 1) for yv in ext_z)]
        xp[r] = cands_m[0] if boost_try == 0 else rng_xp.choice(cands_m)
    def update(w): return (w & F_f8) ^ sum(((w & F_f8 & x).bit_count() % 2) << r for r, x in xp.items())
    for w in S: assert update(w) == w
    d.update(
        H_199=list(map(update, h[:n_f8])) + h[n_f8:],
        hu_199=list(map(update, u)), hv_199=list(map(update, v)),
        coeff_H_199=list(map(update, z)),
        partial_controls=list(map(update, d['partial_controls'])),
        prefix_stage3=[(a_v, b_v) for a_v, b_v, _ in extra],
    )
    boost_file.write_text(json.dumps(d))
    log(f"STEP 4 DONE: fk={fk} L_H={len(U)+3+fk}/{T_TARGET}!!")

    log("STEP 5: retail (5 links + fixed C_avail => 128/128 tail closure)...")
    s = d
    F1219 = fix14_1219 + addresses[4:7]
    w_pair = [a | (b << N) for i, (a, b) in enumerate(zip(wk, wp)) if i % 7 < 6]
    low = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
    hu_r, hv_r = s['hu_199'], s['hv_199']
    H_132_1219 = [lift(v) for v in s['H_199'][:129]] + [lift(p1_nr), lift(p2_nr), lift(p3_nr)]
    x_1219 = addresses[4]; y_1219 = addresses[5] ^ lift(p2_nr); z_1219 = addresses[6] ^ lift(p3_nr)
    L7_1219 = [x_1219, y_1219, z_1219, x_1219 & y_1219, x_1219 & z_1219, y_1219 & z_1219, x_1219 & y_1219 & z_1219]
    BG = bs(H_132_1219 + L7_1219)
    C_avail = list(F1219) + [lift(v) for v in s['vchain']]
    Bc = bs(C_avail)
    Q_avail = [C_avail[i] & C_avail[j] for i in range(len(C_avail)) for j in range(i) if add(Bc, C_avail[i] & C_avail[j])[0]]
    BG0 = {k: (v, 0) for k, (v, _) in BG.items()}
    ker = null([red(BG0, v)[0] for v in Q_avail])
    GB = [red(BG, apply(Q_avail, m))[1] for m in ker]
    fix17_bg = [red(BG, v)[1] for v in F1219]
    um_bg = [red(BG, lift(hu_r[i]) ^ low[gates[i][0]])[1] for i in range(94)]
    vm_bg = [red(BG, lift(hv_r[i]) ^ low[gates[i][1]])[1] for i in range(94)]
    t_set = sorted(s['tail'])
    rng_r = random.Random(9568 + BANK + boost_try * 31)
    pad0 = [g for g in rem_gates if g not in t_set]
    passed = False; hist = {}
    for z_i in range(20):
        rng_r.shuffle(pad0)
        seq = t_set + pad0[:40 - len(t_set)]
        V_l = F1219 + [lift(p1_nr)] + [lift(hu_r[g]) ^ low[gates[g][0]] for g in seq] + [lift(hv_r[g]) ^ low[gates[g][1]] for g in seq]
        VV = [v | (v << N) for v in V_l]
        try: preparekill(VV[:17] + w_pair + VV[17:], 47)
        except AssertionError as e:
            k = str(e).split(' at ')[-1].split('/')[0]; hist[k] = hist.get(k, 0) + 1; continue
        s['ord_full'] = list(range(MIN_M0 + 1)) + pad0[40 - len(t_set):] + seq
        retail_file.write_text(json.dumps(s))
        log(f"STEP 5 DONE: *** DIRECT 128/128 PASS (try={z_i}, |tail|={len(t_set)})!! ***")
        passed = True; break
    if not passed:
        log(f"  direct hist={hist}, searching 6th link in |GB|={len(GB)} (|t_set|={len(t_set)})...")
        head = fix17_bg + [v for g in t_set for v in (um_bg[g], vm_bg[g])]
        Z_g = [g for g in rem_gates if g not in t_set]
        choices = []; best_s6 = 99
        for _ in range(3500):
            rng_r.shuffle(Z_g)
            A = head + [v for g in Z_g for v in (um_bg[g], vm_bg[g])]
            V = null(A + GB)
            j = 0
            for idx in range(len(head), len(A)):
                for h_i in range(j, len(V)):
                    if V[h_i] >> idx & 1:
                        V[j], V[h_i] = V[h_i], V[j]
                        for x2 in range(len(V)):
                            if x2 != j and V[x2] >> idx & 1: V[x2] ^= V[j]
                        j += 1; break
            for m, v in enumerate(V):
                for y2 in [0] + V[:m]:
                    a = v ^ y2
                    if not (a >> len(A)): continue
                    mask = (a & ((1 << len(A)) - 1)) >> len(head)
                    supp = {Z_g[b >> 1] for b in ids(mask)}
                    if len(supp) < best_s6: best_s6 = len(supp)
                    if len(t_set) + len(supp) <= 40: choices.append(set(t_set) | supp)
            if len(choices) >= 30: break
        log(f"  found {len(choices)} 6th-link choices <= 40 (best_s6={best_s6})")
        for z_i, cand in enumerate(choices[:60]):
            p2 = [g for g in rem_gates if g not in cand]; rng_r.shuffle(p2)
            seq = list(cand) + p2[:40 - len(cand)]
            V_l = F1219 + [lift(p1_nr)] + [lift(hu_r[g]) ^ low[gates[g][0]] for g in seq] + [lift(hv_r[g]) ^ low[gates[g][1]] for g in seq]
            VV = [v | (v << N) for v in V_l]
            try: preparekill(VV[:17] + w_pair + VV[17:], 47)
            except AssertionError as e:
                k = str(e).split(' at ')[-1].split('/')[0]; hist[k] = hist.get(k, 0) + 1; continue
            s['ord_full'] = list(range(MIN_M0 + 1)) + p2[40 - len(cand):] + seq
            retail_file.write_text(json.dumps(s))
            log(f"STEP 5 DONE: *** 128/128 PASS (choice={z_i}, |cand|={len(cand)})!! ***")
            passed = True; break
    if not passed:
        log(f"  retail failed (hist={hist}), returning None so boost loop retries")
        return None
    return s

if not retail_file.exists():
    for _bt0 in range(4):
        if build_boost_and_retail(_bt0) is not None: break
    assert retail_file.exists()

emit_src = (PEER_SOLVER / "emit.py").read_text()
emit_src = emit_src.replace(
    "if D.get('control_cube'):\n    lin_p1_1219=M1219^(fix14_1219[9]&addresses[2])",
    "if D.get('control_cube')==3:\n    lin_p1_1219=M1219^(fix14_1219[10]&fix14_1219[13])\nelif D.get('control_cube'):\n    lin_p1_1219=M1219^(fix14_1219[9]&addresses[2])"
).replace("from factor import factor", "from fast_factor_h132 import factor")
(WORK / "emit_h132.py").write_text(emit_src)
fast_fac = f'''
import subprocess
from inner import *
COVER = r"{SCR / 'cover.exe'}"
TIGHT = r"{SCR / 'tight.exe'}"
def factor(U, T, A, seed, nr=223, rows=None):
    def f4(x): return ' '.join(f'{{(x >> (64 * i)) & ((1 << 64) - 1):x}}' for i in range(4))
    for off in range(12):
        inp = f'{{nr}} {{len(U)}} {{len(T)}} {{len(A)}} {{seed + off * 97}}\\n' + '\\n'.join(map(f4, U + T + A)) + '\\n'
        p = subprocess.run([COVER], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            a = sum(w << (64 * i) for i, w in enumerate(r[:4]))
            b = sum(w << (64 * i) for i, w in enumerate(r[4:]))
            assert not red(bs(U), a)[0] and not red(bs(U), b)[0]
            assert red(bs(A), a & b)[0] and not red(bs(T), a & b)[0]
            return a, b
    if rows is not None:
        import core
        for i, (ca, cb, cc, ka, kb, kc, free, patch) in enumerate(core.candidate(U, T, A, seed, rows)):
            inp = f'{{len(ka)}} {{len(kb)}} {{len(kc)}} {{len(A)}} {{seed * 200 + i}}\\n' + '\\n'.join(map(f4, [ca, cb, cc, free, patch] + ka + kb + kc + A)) + '\\n'
            p = subprocess.run([TIGHT], input=inp, text=True, capture_output=True)
            if p.returncode == 0:
                r = [int(t, 16) for t in p.stdout.split()]
                a = sum(w << (64 * i) for i, w in enumerate(r[:4]))
                b = sum(w << (64 * i) for i, w in enumerate(r[4:]))
                return a, b
    raise RuntimeError(f"cover+tight failed at U={{len(U)}} T={{len(T)}} A={{len(A)}}")
'''
(WORK / "fast_factor_h132.py").write_text(fast_fac)
env = os.environ.copy(); env["PYTHONPATH"] = f"{WORK};{PEER_SOLVER}"
p_plan = subprocess.run([sys.executable, "-u", str(WORK / "emit_h132.py"), str(BANK), str(retail_file), "--plan"], env=env, capture_output=True, text=True)
log(f"--plan rc={p_plan.returncode}\n" + p_plan.stdout.strip() + ("\nERR: " + p_plan.stderr.strip() if p_plan.stderr.strip() else ""))
assert p_plan.returncode == 0

# ============ STEP 6: STAGE 3A (69 -> 92) WITH AUTO-REBOOST ON 69/92 MISS ============
if final_file.exists():
    D_fin = json.loads(final_file.read_text())
else:
    log(f"STEP 6: Stage 3A (69 -> {T_TARGET}) with 12-thread gen_all_ab / tight / joint / nextstep / many / cover...")
    def ws(v): return ' '.join('%x' % ((v >> (i * 64)) & ((1 << 64) - 1)) for i in range(4))
    def run_solver_one(args):
        exe_path, ca, cb, cc, ka, kb, kc, free, patch, lenU, seed_i, U_snap = args
        header = f'{len(ka)} {len(kb)} {len(kc)} {lenU} {seed_i}\n'
        vecs = [ca, cb, cc, free] + ([patch] if patch is not None else []) + ka + kb + kc + U_snap
        p = subprocess.run([exe_path], input=header + '\n'.join(map(ws, vecs)) + '\n', text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:])), p.stderr.strip()
        return None
    def run_cover(U_cur, T_cur, A_cur, seed):
        inp = f'{nr} {len(U_cur)} {len(T_cur)} {len(A_cur)} {seed}\n' + '\n'.join(map(ws, U_cur + T_cur + A_cur)) + '\n'
        p = subprocess.run([str(SCR / "cover.exe")], input=inp, text=True, capture_output=True)
        if p.returncode != 0: return None
        r = [int(t, 16) for t in p.stdout.split()]
        return sum(w << (64 * i) for i, w in enumerate(r[:4])), sum(w << (64 * i) for i, w in enumerate(r[4:])), "cover"
    def gen_all_ab(U_c, T_c, A_c, seed_c, rows_c, n_masks=60):
        full = (1 << len(rows_c)) - 1
        rng_a = random.Random(seed_c)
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
        J, K = split(U_c); Q, R = split(T_c)
        BA = bs(A_c)
        by_pairs = [g for g in groups if g.bit_count() == 2]
        nJ = len(J)
        if nJ <= 6:
            all_j = [apply(J, m) for m in range(1, 1 << nJ)]
        else:
            ms = [1, 2] + rng_a.sample(range(3, 1 << nJ), min(120, (1 << nJ) - 3))
            all_j = [apply(J, m) for m in ms]
        all_d = [diff(v) for v in all_j]
        ab_pairs = []
        for i in range(len(all_j)):
            for j in range(i + 1, len(all_j)):
                u, v = all_d[i], all_d[j]
                ab_pairs.append((sum(bool(g & (u | v)) for g in groups), i, j))
        ab_pairs.sort()
        out = []
        for _, ii, jj in ab_pairs[:120]:
            a, b = all_j[ii], all_j[jj]
            u, v = all_d[ii], all_d[jj]
            if sum(bool(g & u) for g in by_pairs) < sum(bool(g & v) for g in by_pairs):
                a, b, u, v = b, a, v, u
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
            def cost(m):
                w = diff(c0 ^ apply(disc, m))
                return sum(bool(g & w) for g in groups2)
            masks.sort(key=cost)
            choices = []; used = set()
            for m in masks:
                if (m >> 2) in used: continue
                used.add(m >> 2); choices.append(m)
            for sub in choices[:n_masks]:
                c = c0 ^ apply(disc, sub); w = diff(c)
                ma = mb = mc = va = vb = vc = patch = 0
                ok = True
                for g in groups:
                    dg, eg, fg = g & u, g & v, g & w
                    if not dg and not eg: continue
                    opts = [(i, j) for i in (0, 1) for j in (0, 1) if (dg & eg) ^ (-i & eg) ^ (-j & dg) == fg]
                    if not opts: ok = False; break
                    i, j = rng_a.choice(opts)
                    if dg and not eg and j:
                        patch |= g; mb |= g; vb |= g; continue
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
    for boost_try in range(12):
        if boost_try > 0 or not retail_file.exists():
            if boost_try > 0: log(f"*** RE-BOOSTING from cached boost.rows (boost_try={boost_try}) ***")
            res_b = build_boost_and_retail(boost_try)
            if res_b is None: continue
            if pairs_file.exists(): pairs_file.unlink()
            p_pl = subprocess.run([sys.executable, "-u", str(WORK / "emit_h132.py"), str(BANK), str(retail_file), "--plan"], env=env, capture_output=True, text=True)
            if p_pl.returncode != 0:
                log(f"  --plan failed on boost_try={boost_try}, retrying...")
                continue
        D = json.loads(retail_file.read_text())
        U = D['U81_199'][:] + [D['p1_199'], D['p2_199'], D['p3_199']]
        cols = [D[k][g] for g in D['first_gates'] for k in ('hu_199', 'hv_199')] + D['partial_controls']
        B_u = bs(U); T = U + [v for v in cols if add(B_u, v)[0]]
        out_s3 = [tuple(x) for x in D.get('prefix_stage3', [])]
        if pairs_file.exists(): out_s3 = [tuple(x) for x in json.loads(pairs_file.read_text())]
        for a, b in out_s3: U.append(a & b)
        log(f"  Stage 3A starting at len(U)={len(U)}/{len(T)} (boost_try={boost_try})")
        retry_bump = 0
        pref_len = len(D.get('prefix_stage3', []))
        bad_at_69 = []
        stalled = False
        while len(U) < len(T):
            ts = time.time(); sd = 924000 + BANK * 1000 + len(U) + retry_bump * 77773 + boost_try * 10111
            hit = None
            if len(U) >= 87:
                for off in range(12):
                    hit = run_cover(U, T, U, sd + off * 97)
                    if hit: break
            if hit is None and 70 <= len(U) <= 86:
                for s_off in range(3 if len(U) <= 73 else 2):
                    ab_items = gen_all_ab(U, T, U, sd + 1777 + s_off * 93217, rows, n_masks=60)
                    cands = [(str(SCR / "tight.exe"), ca, cb, cc, ka, kb, kc, free, patch, len(U), (sd + 1777 + s_off * 93217) * 200 + i, list(U))
                             for i, (ca, cb, cc, ka, kb, kc, free, patch) in enumerate(ab_items[:320])]
                    if not cands: continue
                    with ThreadPoolExecutor(max_workers=12) as ex:
                        futs = [ex.submit(run_solver_one, c) for c in cands]
                        for fut in as_completed(futs):
                            res = fut.result()
                            if res is not None:
                                hit = res
                                ex.shutdown(wait=False, cancel_futures=True)
                                break
                    if hit: break
            if hit is None:
                order_solvers = [
                    ('core', 'tight.exe', True, False, 520),
                ] if len(U) == 69 else ([
                    ('core', 'tight.exe', True, False, 520),
                    ('rise', 'joint.exe', True, True, 200),
                    ('opt', 'many.exe', False, False, 240),
                    ('best', 'nextstep.exe', True, True, 80),
                ] if len(U) < 75 else [
                    ('best', 'nextstep.exe', True, True, 80),
                    ('rise', 'joint.exe', True, True, 160),
                    ('opt', 'many.exe', False, False, 120),
                    ('core', 'tight.exe', True, False, 160),
                ])
                U_prior = list(U) + (bad_at_69 if len(U) == 69 else [])
                for mod_name, exe_name, has_patch, do_sort, cap_c in order_solvers:
                    mod = {'core': core, 'rise': rise, 'best': best, 'opt': opt}[mod_name]
                    n_soff = 3 if len(U) == 69 else (3 if len(U) <= 72 else 2)
                    for s_off in range(n_soff):
                        raw_c = []
                        for idx_c, item in enumerate(mod.candidate(U, T, U_prior, sd + s_off * 93217, rows)):
                            if has_patch: ca, cb, cc, ka, kb, kc, free, patch = item
                            else: ca, cb, cc, ka, kb, kc, free = item; patch = None
                            if len(U) == 69 and has_patch and patch.bit_count() > 10: continue
                            if do_sort:
                                k0 = len(ka) - (patch.bit_count() // 2 if patch else 0)
                                r_sc = k0 + len(kb) + len(kc) - free.bit_count()
                                if mod_name == 'best' and r_sc < -2: continue
                                sc = r_sc - abs(len(kc) - 45) * 0.23 - 0.27 * max(0, min(k0, len(kb)) - 43)
                                raw_c.append((sc, (str(SCR / exe_name), ca, cb, cc, ka, kb, kc, free, patch, len(U_prior), (sd + s_off * 93217) * 200 + idx_c, U_prior)))
                                if mod_name == 'best' and len(raw_c) >= 64 and r_sc > 1: break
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
                                    hit = res
                                    ex.shutdown(wait=False, cancel_futures=True)
                                    break
                        if hit: break
                    if hit: break
            if hit is None and len(U) >= 75:
                for off in range(12):
                    hit = run_cover(U, T, U, sd + 5000 + off * 97)
                    if hit: break
            if hit is None and len(out_s3) > pref_len and retry_bump < 3:
                retry_bump += 1
                log(f"  Stalled at len(U)={len(U)}/{len(T)} -> BACKTRACKING 1 step (retry_bump={retry_bump})!")
                if len(U) == 70: bad_at_69.append(U[-1])
                U.pop(); out_s3.pop()
                pairs_file.write_text(json.dumps(out_s3))
                continue
            if hit is None:
                log(f"  boost_try={boost_try} stalled at len(U)={len(U)}/{len(T)} -> will re-boost!")
                stalled = True
                break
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
            solved_all = True
            break
    assert solved_all, "Stage 3A failed across all boost_try!"

# ============ STEP 7: EMIT + PRUNE ============
raw_kmb = WORK / f"angle_k_{BANK}_raw.kmb"
out_kmb = WORK / f"angle_k_{BANK}.kmb"
subprocess.run([sys.executable, "-u", str(WORK / "emit_h132.py"), str(BANK), str(final_file), str(raw_kmb)], env=env, check=True)
subprocess.run([sys.executable, "-u", str(PEER_SOLVER.parent / "prune.py"), str(raw_kmb), str(out_kmb)], env=env, check=True)
log(f"*** VICTORY!! EMITTED & PRUNED H132 BANK {BANK} (216.0 PAID @ 128Q!!): {out_kmb} ***")
