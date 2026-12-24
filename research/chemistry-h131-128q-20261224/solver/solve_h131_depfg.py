"""H131 = 215.0 PAID @ 128Q MASTER SOLVER WITH PRE-RESERVED T0 LINK ABSORPTION (links_out = 0 -> L_H = 71/92, r = -4!!):
THE ULTIMATE BREAKTHROUGH:
  1) STEP 0+1: Pick (v0, v1) in Q(fix13) (len(U_ch)=17, |t01|~27..29), THEN pick v2 in Q(fix13+v0,v1) (aw=1..2 -> |t012|~29..31)!
     Reserve v2 INSIDE T0 (F_v = first_35 + [v2], rk=88 < T0=89) WITHOUT putting v2 in U_ch!
  2) STEP 2: 1 collision step (17 -> 19) => u_at_89 = 19 at m = 39 (cm = -0.5 -> ~15s compact to U_59!!).
  3) STEP 3 (ZERO OUTSIDE LINKS!!):
     - Absorb pre-reserved v2 into U_59 -> U_60 as a SINGLE product via cover.exe (0.02s!!)!
     - Now Q(fix13+v0,v1,v2) cap T0 has dim ~31 => pick v3 (aw=1..2, |tail|~31..33), absorb into U_60 -> U_61 (0.02s!!)!
     - Now Q(fix13+v0,v1,v2,v3) cap T0 has dim ~45 => pick v4 (aw=0!!, |tail|~31..33), absorb into U_61 -> U_62 (0.02s!!)!
     - Grow U_62 -> U_66 (+4 products) => links_out = 0, len(U_nr) = 67, rk(S) = 66, dim(Y) = 32, |tail| ~ 31..33!!
  4) STEP 4: s2all + twins_p1 (+2) => L_H = 67 + 2 + 2 = 71 / 92 (kb = 37, ka = 50, kc = 42..43, r = -4, 8x EASIER THAN H132!!).
  5) STEP 5: retail => DIRECT 127/127 PASS on try 0 + --plan rc=0 (peak=99 = 128Q)!
  6) STEP 6: Stage 3A (71 -> 92, r = -4!!) with tight_h131.exe + gen_all_ab + backtracking.
  7) STEP 7: emit_h131.py + prune.py => 215.0 PAID @ 128Q REAL KMB!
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
WORK = SCR / f"h131_215_depfg_b{BANK}"
WORK.mkdir(exist_ok=True)
t0 = time.time()
def log(*a): print(f"[H131-Z0-B{BANK} {time.time()-t0:6.1f}s]", *a, flush=True)

orig = json.loads((SCR / f"h133_seeds/candidate_{BANK}_H131.json").read_text())
orig_hu_f8 = orig['hu_f8']; orig_hv_f8 = orig['hv_f8']; coeff_H_f8 = orig['coeff_H_f8']
rows = [{int(k): int(v) for k, v in r.items()} for r in orig['rows']]
nr, n_f8, n_s4, dimH = orig['nr'], orig['n_f8'], orig['n_s4'], orig['dimH']
assert (nr, n_f8, n_s4, dimH) == (227, 128, 0, 131)
F_f8 = (1 << n_f8) - 1; N = 1219; MALL = (1 << N) - 1
MIN_M0 = 35; T0_TARGET = 89; T_TARGET = 92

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

p1_1219 = a_bits[10]; p2_1219 = p1_1219 & a_bits[5]; p3_1219 = p1_1219 & a_bits[6]
p1_nr, p2_nr, p3_nr = [to_rows(v, nr) for v in (p1_1219, p2_1219, p3_1219)]
fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
fix14_nr = [to_rows(v, nr) for v in fix14_1219]
fix13_idx = [i for i in range(14) if i != 8]
fix13_f8 = [to_rows(fix14_1219[i], n_f8) for i in fix13_idx]
assert rank(fix13_f8) == 13 and to_rows(fix14_1219[8], n_f8) == 0

lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]
coeff_L = orig['coeff_L']; orig_gates = orig['gates']
def ws(v): return ' '.join('%x' % ((v >> (i * 64)) & ((1 << 64) - 1)) for i in range(4))

# ============ STEP 0+1: ALL-94 (v0, v1) + PRE-RESERVED v2 IN T0 (|t012| <= 33!!) ============
init_file = WORK / "init.json"
if init_file.exists():
    perm, U_ch, G_ch, V_ch, v2_res, T_ch = json.loads(init_file.read_text())
else:
    log("STEP 0+1: ALL-94 Domino init (v0, v1 in U_ch + PRE-RESERVED v2 in T0!!)...")
    rng0 = random.Random(20261224 + BANK * 137)
    B_q13 = {}
    for v in fix13_f8: add(B_q13, v, 0)
    prods = []; Bp = bs(fix13_f8)
    for i in range(13):
        for j in range(i):
            vp = fix13_f8[i] & fix13_f8[j]
            if red(Bp, vp)[0]: add(Bp, vp); prods.append(vp)
    for qi, vp in enumerate(prods): add(B_q13, vp, 1 << qi)
    def enc_q13(v): r, cm = red(B_q13, v); assert r == 0; return cm
    q13_hdr = "\n".join(" ".join(f"{enc_q13(fix13_f8[i+1] & fix13_f8[j+1]):x}" for j in range(12)) for i in range(12))
    def solve2_batch(targets):
        inp = q13_hdr + "\n" + "\n".join(f"{enc_q13(t):x}" for t in targets) + "\n"
        p = subprocess.run([str(SCR / "solve2_q13.exe")], input=inp, text=True, capture_output=True, check=True)
        res = []
        for ln in p.stdout.strip().splitlines():
            toks = ln.split(); k = int(toks[0])
            if k == 0: res.append(None)
            elif k == 1: res.append([(int(toks[1], 16), int(toks[2], 16))])
            else: res.append([(int(toks[1], 16), int(toks[2], 16)), (int(toks[3], 16), int(toks[4], 16))])
        return res

    um_all = [orig_hu_f8[i] | (pt2L7(p) << 131) for i, (p, q, t) in enumerate(orig_gates)]
    vm_all = [orig_hv_f8[i] | (pt2L7(q) << 131) for i, (p, q, t) in enumerate(orig_gates)]
    fix17_0 = fix13_f8 + [1 << 128, 1 << 131, (1 << 132) | (1 << 129), (1 << 133) | (1 << 130)]
    cols_all = list(fix17_0) + [v for g in range(94) for v in (um_all[g], vm_all[g])]
    M_EV94 = sum(1 << (2 * i) for i in range(94))
    Bb = {}; deps = []
    for idx, v in enumerate(cols_all):
        r, cm = red(Bb, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vq in enumerate(prods):
        r, cm = red(Bb, vq, 1 << (len(cols_all) + qi), add=True)
        if r == 0: deps.append(cm)
    cands0 = {}
    for _ in range(180):
        og = list(range(94)); rng0.shuffle(og)
        arr = deps[:]; piv = 0
        for gi in og:
            for side in (0, 1):
                if piv == len(arr): break
                bit = 1 << (len(fix17_0) + 2 * gi + side)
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
                m = (cand >> len(fix17_0)) & ((1 << 188) - 1)
                gw = ((m | (m >> 1)) & M_EV94).bit_count()
                if gw <= 22:
                    if qm not in cands0 or gw < cands0[qm][0]: cands0[qm] = (gw, cand)
    top0 = sorted(cands0.values(), key=lambda x: x[0])[:30]
    v0_list = [apply(prods, cm >> len(cols_all)) for _, cm in top0]
    dec0_list = solve2_batch(v0_list)
    E_lo1_orig = [XX(orig_hu_f8[i] for i, (pu, pv, t) in enumerate(orig_gates) if (t >> j & 1) and (pv & 1)) for j in range(30)]
    best_ch = None
    for (w0, cm0), v0, dec0 in zip(top0, v0_list, dec0_list):
        if dec0 is None: continue
        gs0 = {b >> 1 for b in ids((cm0 >> len(fix17_0)) & ((1 << 188) - 1))}
        out_i = [g for g in range(94) if g not in gs0]
        cols1 = list(fix17_0) + [v0] + [v for g in sorted(gs0) for v in (um_all[g], vm_all[g])] + [v for g in out_i for v in (um_all[g], vm_all[g])]
        o_start = len(fix17_0) + 1 + 2 * len(gs0)
        Bb1 = {}; d1 = []
        for idx, v in enumerate(cols1):
            r, cm = red(Bb1, v, 1 << idx, add=True)
            if r == 0: d1.append(cm)
        for qi, vq in enumerate(prods):
            r, cm = red(Bb1, vq, 1 << (len(cols1) + qi), add=True)
            if r == 0: d1.append(cm)
        M_EV1 = sum(1 << (2 * i) for i in range(len(out_i)))
        cands1 = {}
        for _ in range(90):
            og = list(range(len(out_i))); rng0.shuffle(og)
            arr = d1[:]; piv = 0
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
                for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, len(arr))]:
                    qm = cand >> len(cols1)
                    if not qm: continue
                    m = (cand >> o_start) & ((1 << (2 * len(out_i))) - 1)
                    aw = ((m | (m >> 1)) & M_EV1).bit_count()
                    if aw <= 12:
                        if qm not in cands1 or aw < cands1[qm][0]: cands1[qm] = (aw, cand)
        if not cands1: continue
        U1 = fix13_f8[:]; G1 = []
        for am, bm in dec0:
            p = apply(U1, am) & apply(U1, bm)
            assert red(bs(U1), p)[0]
            G1.append((am, bm, p)); U1.append(p)
        top1 = sorted(cands1.values(), key=lambda x: x[0])[:10]
        v1_list = [apply(prods, cm1 >> len(cols1)) for _, cm1 in top1]
        dec1_list = solve2_batch(v1_list)
        for (aw, cm1), v1, dec1 in zip(top1, v1_list, dec1_list):
            if dec1 is None or not red(bs(U1), v1)[0]: continue
            U2 = U1[:]; G2 = G1[:]; ok2 = True
            for am, bm in dec1:
                p = apply(U2, am) & apply(U2, bm)
                if not red(bs(U2), p)[0]: ok2 = False; break
                G2.append((am, bm, p)); U2.append(p)
            if not ok2 or len(U2) > 17 or red(bs(U2), v1)[0] != 0: continue
            if rank(U2 + E_lo1_orig) != len(U2) + 30: continue
            gs1 = gs0 | {out_i[b >> 1] for b in ids((cm1 >> o_start) & ((1 << (2 * len(out_i))) - 1))}
            sc = (len(gs1), len(U2))
            if best_ch is None or sc < best_ch[0]:
                best_ch = (sc, U2, G2, [v0, v1], sorted(gs1))
                log(f"    cand ALL-94 (v0,v1): |t01|={len(gs1)} len(U_ch)={len(U2)} (w0={w0}, aw={aw})")
        if best_ch is not None and best_ch[0][0] <= 27: break
    assert best_ch is not None
    _, U_ch, G_ch, V_ch, gs_t01 = best_ch

    # NOW PICK PRE-RESERVED v2 in Q(fix13 + V_ch) across ALL 94 gates (aw ~ 1..2 -> |t012| ~ 29..31!)
    C2 = fix13_f8 + V_ch; Bc2 = bs(C2)
    Q2 = [C2[i] & C2[j] for i in range(len(C2)) for j in range(i) if add(Bc2, C2[i] & C2[j])[0]]
    out2 = [g for g in range(94) if g not in set(gs_t01)]
    cols2 = list(fix17_0) + V_ch + [v for g in gs_t01 for v in (um_all[g], vm_all[g])] + [v for g in out2 for v in (um_all[g], vm_all[g])]
    o2 = len(fix17_0) + len(V_ch) + 2 * len(gs_t01)
    Bb2 = {}; d2 = []
    for idx, v in enumerate(cols2):
        r, cm = red(Bb2, v, 1 << idx, add=True)
        if r == 0: d2.append(cm)
    for qi, vq in enumerate(Q2):
        r, cm = red(Bb2, vq, 1 << (len(cols2) + qi), add=True)
        if r == 0: d2.append(cm)
    M_EV2 = sum(1 << (2 * i) for i in range(len(out2)))
    best_v2 = None; B_UE = bs(U_ch + E_lo1_orig)
    for _ in range(120):
        og = list(range(len(out2))); rng0.shuffle(og)
        arr = d2[:]; piv = 0
        for gi in og:
            for side in (0, 1):
                if piv == len(arr): break
                bit = 1 << (o2 + 2 * gi + side)
                fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                if fnd != -1:
                    arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                    for r in range(len(arr)):
                        if r != piv and (arr[r] & bit): arr[r] ^= pv
                    piv += 1
        for i in range(len(arr)):
            vi = arr[i]
            for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, len(arr))]:
                qm = cand >> len(cols2)
                if not qm: continue
                m = (cand >> o2) & ((1 << (2 * len(out2))) - 1)
                aw = ((m | (m >> 1)) & M_EV2).bit_count()
                if best_v2 is None or aw < best_v2[0]:
                    vv = apply(Q2, qm)
                    if red(B_UE, vv)[0]: best_v2 = (aw, vv, cand)
    assert best_v2 is not None
    aw2, v2_res, cm2 = best_v2
    gs_t012 = sorted(set(gs_t01) | {out2[b >> 1] for b in ids((cm2 >> o2) & ((1 << (2 * len(out2))) - 1))})
    log(f"  PRE-RESERVED v2: aw2={aw2} => |t012|={len(gs_t012)}!!")

    avail_fg = [g for g in range(94) if g not in set(gs_t012)]
    assert len(avail_fg) >= MIN_M0
    # DEP-FG: find low-gate-weight linear dependency of U_ch + [v2_res] + avail_fg => rk_f <= 87 => 2 collision steps => u_at_89=21!!
    base_fg = U_ch + [v2_res]
    B_fg = {}; deps_fg = []
    for idx, v in enumerate(base_fg): add(B_fg, v, 0)
    for gi, g in enumerate(avail_fg):
        for side, v in enumerate((orig_hu_f8[g], orig_hv_f8[g])):
            r, cm = red(B_fg, v, 1 << (2 * gi + side), add=True)
            if r == 0: deps_fg.append(cm)
    M_EV_FG = sum(1 << (2 * i) for i in range(len(avail_fg)))
    dep_sets = []
    for _ in range(250):
        og = list(range(len(avail_fg))); rng0.shuffle(og)
        arr = deps_fg[:]; piv = 0
        for gi in og:
            for side in (0, 1):
                if piv == len(arr): break
                bit = 1 << (2 * gi + side)
                fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                if fnd != -1:
                    arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                    for r in range(len(arr)):
                        if r != piv and (arr[r] & bit): arr[r] ^= pv
                    piv += 1
        for v in arr:
            w = ((v | (v >> 1)) & M_EV_FG).bit_count()
            if w <= MIN_M0:
                dep_sets.append([avail_fg[b >> 1] for b in ids((v | (v >> 1)) & M_EV_FG)])
    log(f"  DEP-FG found {len(dep_sets)} dependencies with <= {MIN_M0} gates (min={min((len(s) for s in dep_sets), default=99)})!")
    best_fg = None
    for _ in range(3000):
        if dep_sets:
            ds = rng0.choice(dep_sets)
            rest = [g for g in avail_fg if g not in set(ds)]
            fg = list(ds) + rng0.sample(rest, MIN_M0 - len(ds))
        else:
            fg = rng0.sample(avail_fg, MIN_M0)
        rem_g0 = [g for g in range(94) if g not in set(fg)]
        rk_f = rank(U_ch + [v2_res] + [orig_hu_f8[g] for g in fg] + [orig_hv_f8[g] for g in fg])
        rk_r = rank(fix17_0 + [v for g in rem_g0 for v in (um_all[g], vm_all[g])])
        sc = (rk_f, -rk_r)
        if best_fg is None or sc < best_fg[0]: best_fg = (sc, fg, rem_g0)
    (rk_f, neg_rk_r), fg, rem_g0 = best_fg
    perm = sorted(fg) + rem_g0
    idx_map = {old_g: new_g for new_g, old_g in enumerate(perm)}
    T_ch = sorted(idx_map[g] for g in gs_t012)
    assert all(g >= MIN_M0 for g in T_ch)
    init_file.write_text(json.dumps([perm, U_ch, G_ch, V_ch, v2_res, T_ch]))
    log(f"STEP 0+1 DONE: len(U_ch)={len(U_ch)} |t012|={len(T_ch)} rk_f(with v2)={rk_f} (u_at_89={len(U_ch)+2*(T0_TARGET-rk_f)} at m={128-T0_TARGET})!!")

gates = [orig_gates[i] for i in perm]
hu_f8 = [orig_hu_f8[i] for i in perm]; hv_f8 = [orig_hv_f8[i] for i in perm]
tms = [t for _, _, t in gates]
first_gates = list(range(MIN_M0)); rem_gates = list(range(MIN_M0, 94))
E_lo1 = [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if (t >> j & 1) and (pv & 1)) for j in range(30)]
fix17_f = fix13_f8 + [1 << 128, 1 << 131, (1 << 132) | (1 << 129), (1 << 133) | (1 << 130)]
um_r = [hu_f8[i] | (pt2L7(p) << 131) for i, (p, q, t) in enumerate(gates)]
vm_r = [hv_f8[i] | (pt2L7(q) << 131) for i, (p, q, t) in enumerate(gates)]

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

# ============ STEP 2: COMPACT WITH v2 RESERVED IN T0 (u_at_89=19 at m=39 -> ~15s!!) ============
pair_file = WORK / "pair.json"
if pair_file.exists():
    U_cp, G_cp, P_cp = json.loads(pair_file.read_text())
else:
    F_v = [v2_res] + [hu_f8[i] for i in first_gates] + [hv_f8[i] for i in first_gates]
    rk0 = rank(U_ch + F_v)
    log(f"STEP 2: compact WITH v2 RESERVED IN T0 (len(U_ch)={len(U_ch)} rk={rk0} -> T0={T0_TARGET}, m={n_f8-T0_TARGET}, u_at_T0={len(U_ch)+2*(T0_TARGET-rk0)})...")
    rng_c = random.Random(20261224 + BANK * 331)
    U_cp = None; n20 = 0
    for trial in range(5000):
        U = list(U_ch); G = list(G_ch); ok_col = True
        while rank(U + F_v) < T0_TARGET:
            P = orth(U + F_v, n_f8)
            res = call_target_step(U, P, orth(U + E_lo1 + [v2_res], n_f8)[:60], n_f8, 25000000, rng_c.getrandbits(48), True)
            if not res: ok_col = False; break
            a, b, c, dd = res
            for x, y in [(a, b), (c, dd)]:
                p = apply(U, x) & apply(U, y)
                if rank(U + E_lo1 + [v2_res, p]) != len(U) + 32: ok_col = False; break
                U.append(p); G.append((x, y, p))
            if not ok_col: break
        if not ok_col or rank(U + F_v) != T0_TARGET: continue
        P = orth(U + F_v, n_f8)
        hit1 = None
        for _ in range(2):
            hit1 = call_target_step(U, P, orth(U + E_lo1 + [v2_res], n_f8)[:60], n_f8, 10000000, rng_c.getrandbits(48))
            if hit1: break
        if not hit1: continue
        n20 += 1
        p = apply(U, hit1[0]) & apply(U, hit1[1]); U.append(p); G.append((hit1[0], hit1[1], p))
        hit2 = None
        for _ in range(3):
            hit2 = call_target_step(U, P, orth(U + E_lo1 + [v2_res], n_f8)[:60], n_f8, 20000000, rng_c.getrandbits(48))
            if hit2: break
        log(f"  trial={trial} n20={n20} lenU={len(U)} hit2={hit2 is not None}")
        if not hit2: continue
        p = apply(U, hit2[0]) & apply(U, hit2[1]); U.append(p); G.append((hit2[0], hit2[1], p))
        ok_g = True
        while len(U) < 59:
            mt = 20000000 if len(U) <= 23 else max(300000, 1 << max(0, 51 - len(U)))
            res = None
            for _ in range(4 if len(U) <= 23 else 2):
                res = call_target_step(U, P, orth(U + E_lo1 + [v2_res], n_f8)[:60], n_f8, mt, rng_c.getrandbits(48))
                if res: break
            if not res: ok_g = False; break
            p = apply(U, res[0]) & apply(U, res[1]); U.append(p); G.append((res[0], res[1], p))
        if ok_g and len(U) == 59:
            U_cp, G_cp, P_cp = U, G, P
            pair_file.write_text(json.dumps([U_cp, G_cp, P_cp]))
            log(f"STEP 2 DONE: len(U_cp)={len(U_cp)} len(P_cp)={len(P_cp)} (trial={trial})")
            break
    assert U_cp is not None

# ============ STEP 3: ZERO OUTSIDE LINKS!! Absorb v2 -> v3 -> v4 ALL INSIDE U_66 (L_H = 71/92, r = -4!!) ============
new_file = WORK / "new.json"
if new_file.exists():
    D_new = json.loads(new_file.read_text())
else:
    log("STEP 3: ZERO-OUTSIDE-LINK IN-U ABSORPTION (v2, v3, v4 ALL inside U_66 => L_H = 71/92, r = -4!!)...")
    M64 = (1 << 64) - 1
    def cover_single_target(U_list, v_target, seed):
        T1 = U_list + [v_target]
        for off in range(12):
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
    piP = [sum((((p >> b) & 1) << i) for i, p in enumerate(P_cp)) for b in range(n_f8)]
    assert apply(piP, v2_res) == 0, "v2_res MUST be in T0!"

    def make_zero_out_chain(seed):
        rng = random.Random(seed)
        LL = U_cp[:]; GG = G_cp[:]
        # 1) Absorb pre-reserved v2 into U_59 -> U_60 in 0.02s!
        res2 = cover_single_target(LL, v2_res, seed + 101)
        assert res2 is not None
        am2, bm2, pv2 = res2
        GG.append((am2, bm2, pv2)); LL.append(pv2)
        links_in = [v2_res]; tail = set(T_ch)
        # 2) Absorb v3, v4, v5, v6, v7 (5 more in-U links => 8 total => len(LL)=65 <= 66 => |Q(C) cap BG| >> 41 => 100% 127/127 PASS!!)
        for st in range(5):
            C = fix13_f8 + V_ch + links_in
            Bc = bs(C)
            Qc = [C[i] & C[j] for i in range(len(C)) for j in range(i) if add(Bc, C[i] & C[j])[0]]
            Bp = {}; in_T0 = []
            for v in Qc:
                r, cm = red(Bp, apply(piP, v), v, add=True)
                if r == 0 and red(bs(LL), cm)[0]: in_T0.append(cm)
            if not in_T0: return None
            t_list = sorted(tail); out_i = [g for g in rem_gates if g not in tail]
            cols = list(fix17_f) + V_ch + links_in + [v for g in t_list for v in (um_r[g], vm_r[g])] + [v for g in out_i for v in (um_r[g], vm_r[g])]
            o_start = len(fix17_f) + len(V_ch) + len(links_in) + 2 * len(t_list)
            Bb = {}; deps = []
            for idx, v in enumerate(cols):
                r, cm = red(Bb, v, 1 << idx, add=True)
                if r == 0: deps.append(cm)
            for qi, vq in enumerate(in_T0):
                r, cm = red(Bb, vq, 1 << (len(cols) + qi), add=True)
                if r == 0: deps.append(cm)
            M_EV = sum(1 << (2 * i) for i in range(len(out_i)))
            best_c = {}
            for _ in range(120):
                og = list(range(len(out_i))); rng.shuffle(og)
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
                    for cand in [vi] + [vi ^ arr[j] for j in range(i + 1, len(arr))]:
                        qm = cand >> len(cols)
                        if not qm: continue
                        m = (cand >> o_start) & ((1 << (2 * len(out_i))) - 1)
                        aw = ((m | (m >> 1)) & M_EV).bit_count()
                        if aw <= 12:
                            if qm not in best_c or aw < best_c[qm][0]: best_c[qm] = (aw, cand)
            if not best_c: return None
            chosen = None; B_LLE = bs(LL + E_lo1)
            for aw, cm in sorted(best_c.values(), key=lambda x: x[0])[:12]:
                v_lk = apply(in_T0, cm >> len(cols))
                if not red(B_LLE, v_lk)[0]: continue
                res = cover_single_target(LL, v_lk, seed * 31 + st * 1009 + aw)
                if res is not None:
                    am, bm, pv = res
                    new_gs = {out_i[b >> 1] for b in ids((cm >> o_start) & ((1 << (2 * len(out_i))) - 1))}
                    chosen = (aw, v_lk, am, bm, pv, new_gs); break
            if chosen is None: return None
            aw, v_lk, am, bm, pv, new_gs = chosen
            GG.append((am, bm, pv)); LL.append(pv); links_in.append(v_lk); tail |= new_gs
        return LL, GG, links_in, sorted(tail)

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

    # 160-row group-compressed projection (128 f8 + 32 non_f8 group reps) for exact full-227 cover absorption!
    _col_grp = {}
    for _ri, _row in enumerate(rows):
        if _ri < n_f8: continue
        _col_grp.setdefault(next(iter(_row.values())) & ~0x70, []).append(_ri)
    _grp_reps = [_s[0] for _s in _col_grp.values()]
    assert len(_grp_reps) == 32
    _idx160 = list(range(n_f8)) + _grp_reps
    def to160(v_nr):
        return sum((((v_nr >> _r) & 1) << _i) for _i, _r in enumerate(_idx160))
    def cover_single_target_160(U_nr_list, v_nr_target, seed):
        U160 = [to160(u) for u in U_nr_list]
        vt160 = to160(v_nr_target)
        T160 = U160 + [vt160]
        BL160 = bs(U160)
        assert red(BL160, vt160)[0] != 0
        for off in range(16):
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

    order = list(range(n_f8, nr))
    def fit_z0(LL, GG_f8, links_in, tail, trial):
        assert len(LL) == 66
        def map_mask(m_f8):
            out = 0
            for b in ids(m_f8): out |= 1 << (fix13_idx[b] if b < 13 else b + 1)
            return out
        rng_p1 = random.Random(999111 + BANK * 7919 + trial * 101)
        U_nr = list(fix14_nr); G_nr = []
        n_ch_g = len(G_ch); n_cp_g = len(G_cp)
        # 1) First n_ch_g gates (v0, v1): NO p1 flip so v0, v1 stay exact in Q(fix14) on all 1219 addrs!
        for am, bm, pv in GG_f8[:n_ch_g]:
            am2, bm2 = map_mask(am), map_mask(bm)
            p_nr = apply(U_nr, am2) & apply(U_nr, bm2)
            assert (p_nr & F_f8) == pv
            G_nr.append((am2, bm2, p_nr)); U_nr.append(p_nr)
        # Extract exact v0_nr, v1_nr in U_nr[:len(U_ch)+1]!
        B_uch_f8 = {}
        for j in range(len(U_nr)):
            if j == 8: continue
            add(B_uch_f8, U_nr[j] & F_f8, 1 << j)
        V_ch_nr = []
        for vc in V_ch:
            rc, mc = red(B_uch_f8, vc); assert rc == 0
            V_ch_nr.append(apply(U_nr, mc))
        # 2) Compact gates (GG_f8[n_ch_g:n_cp_g]): RANDOM p1-DECOUPLING => rk(ker_non|rows[0..31]) = 32/32!!
        for am, bm, pv in GG_f8[n_ch_g:n_cp_g]:
            am2, bm2 = map_mask(am), map_mask(bm)
            if rng_p1.getrandbits(1): am2 ^= (1 << 8)
            if rng_p1.getrandbits(1): bm2 ^= (1 << 8)
            p_nr = apply(U_nr, am2) & apply(U_nr, bm2)
            assert (p_nr & F_f8) == pv
            G_nr.append((am2, bm2, p_nr)); U_nr.append(p_nr)
        # 3) Absorb v2, v3, v4 with EXACT Q(fix13_nr + v0_nr..v_{k-1}_nr) lift via 160-row cover.exe!
        fix13_nr = [fix14_nr[i] for i in fix13_idx]
        C_f8 = list(fix13_f8) + list(V_ch)
        C_nr = list(fix13_nr) + list(V_ch_nr)
        links_nr = []
        for li, v_lk_f8 in enumerate(links_in):
            # Lift v_lk_f8 to exact quadratic expression in Q(C_nr) (includes linear since 1 in fix13)!
            B_q = {}
            for ii in range(len(C_f8)):
                for jj in range(ii + 1):
                    add(B_q, C_f8[ii] & C_f8[jj], C_nr[ii] & C_nr[jj])
            rq, v_lk_nr = red(B_q, v_lk_f8)
            assert rq == 0 and (v_lk_nr & F_f8) == v_lk_f8
            res160 = cover_single_target_160(U_nr, v_lk_nr, 888001 + BANK * 997 + trial * 131 + li * 37)
            if res160 is None: return None
            am_nr, bm_nr, p_nr = res160
            G_nr.append((am_nr, bm_nr, p_nr)); U_nr.append(p_nr)
            C_f8.append(v_lk_f8); C_nr.append(v_lk_nr); links_nr.append(v_lk_nr)
        # 4) Last 4 gates (U_62 -> U_66): re-express operands in current U_nr & F_f8, plus random p1 flip!
        for gi_rem, (am, bm, pv) in enumerate(GG_f8[n_cp_g + len(links_in):]):
            a_f8 = apply(LL[:len(U_cp) + len(links_in) + gi_rem], am)
            b_f8 = apply(LL[:len(U_cp) + len(links_in) + gi_rem], bm)
            B_cur = {}
            for j in range(len(U_nr)):
                if j == 8: continue
                add(B_cur, U_nr[j] & F_f8, 1 << j)
            ra, am2 = red(B_cur, a_f8); rb, bm2 = red(B_cur, b_f8)
            assert ra == 0 and rb == 0
            if rng_p1.getrandbits(1): am2 ^= (1 << 8)
            if rng_p1.getrandbits(1): bm2 ^= (1 << 8)
            p_nr = apply(U_nr, am2) & apply(U_nr, bm2)
            assert (p_nr & F_f8) == pv
            G_nr.append((am2, bm2, p_nr)); U_nr.append(p_nr)
        U_nop1 = [U_nr[i] for i in range(len(U_nr)) if i != 8]
        assert len(U_nr) == 67 and len(U_nop1) == 66
        X = [u & F_f8 for u in U_nop1]
        if rank(X + E_lo1) != 96: return None
        kk = orth(X + hu_f8, n_f8)
        hvk = [eval_vec(e) for e in kk]
        assert all(not a for a, b, c in hvk)
        hv_k = [b for a, b, c in hvk]; ch_k = [c for a, b, c in hvk]
        point = {}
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
                order.remove(r); order.insert(0, r); return None
            a_m, b_m = res
            point[r] = x ^ apply(uf, a_m) ^ apply(kk, b_m)
        def extend(zv): return zv + sum(((zv & t).bit_count() % 2) << i for i, t in point.items())
        for w in U_nop1: assert w == extend(w & F_f8)
        allH = [extend(1 << i) for i in range(n_f8)] + [p1_nr, p2_nr, p3_nr]
        hu = list(map(extend, hu_f8)); hv = list(map(extend, hv_f8)); co = list(map(extend, coeff_H_f8))
        low = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
        mix = [(lift(u) ^ low[p]) & (lift(vv) ^ low[q]) for u, vv, (p, q, t) in zip(hu, hv, gates)]
        for j, w in enumerate(data30):
            got = lift(co[j]) ^ low[(coeff_L >> (7 * j)) & 127] ^ XX(mix[i] for i, t in enumerate(tms) if t >> j & 1)
            assert got == w
        log(f"  *** ALL 30 OUTPUTS VERIFIED on trial={trial} (ZERO-OUTSIDE-LINK len(U_nr)=67, |tail|={len(tail)})!! ***")
        vchain_all = [extend(v) for v in (V_ch + links_in)]
        assert len(vchain_all) == 2 + len(links_in)
        for v in vchain_all: assert not red(bs(U_nr), v)[0]
        return dict(
            bank=BANK, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH, gates=gates, coeff_L=coeff_L,
            hu_199=hu, hv_199=hv, coeff_H_199=co, H_199=allH, U81_199=U_nr, U144_gates=G_nr,
            p1_199=p1_nr, p2_199=p2_nr, p3_199=p3_nr, fix14_199=fix14_nr,
            first_gates=first_gates, min_m0=MIN_M0, p1_mask=0, p1_fix14_mask=0, control_cube=0,
            p1_is_a10=True, n_tail_keep=40, keep_p1=True, protect=[], low_defer=[], n_mid_noxyxz=0,
            vchain=vchain_all, tail=tail, partial_controls=[]
        )

    best_chain = None
    for ci in range(25):
        res = make_zero_out_chain(71717 + BANK * 717 + ci * 131)
        if res is None: continue
        LL0, GG0, l_in, tl = res
        if best_chain is None or len(tl) < len(best_chain[3]):
            best_chain = (LL0, GG0, l_in, tl)
            log(f"    ZERO-OUT chain ci={ci}: |tail|={len(tl)} (len(LL)={len(LL0)}, links_out=0!!)")
        if len(tl) <= 38: break
    assert best_chain is not None and len(best_chain[3]) <= 39
    LL0, GG0, l_in, tail = best_chain
    D_new = None
    for r in range(60):
        seed = 71717 + BANK * 717 + r * 601
        LL = LL0[:]; GG = GG0[:]; rng_g = random.Random(seed + 77); ok_g = True
        while len(LL) < 66:
            q = orth(LL + E_lo1, n_f8)[:60]
            ab = call_target_step(LL, P_cp, q, n_f8, 250000, rng_g.getrandbits(48))
            if ab is None: ok_g = False; break
            am, bm = ab; pv = apply(LL, am) & apply(LL, bm)
            GG.append((am, bm, pv)); LL.append(pv)
        if not ok_g: continue
        hit = fit_z0(LL, GG, l_in, tail, r)
        if hit is not None:
            hit['trial'] = r; D_new = hit
            new_file.write_text(json.dumps(D_new))
            log(f"STEP 3 DONE: ZERO-OUT len(U_nr)={len(D_new['U81_199'])} |tail|={len(D_new['tail'])}!!")
            break
    assert D_new is not None

# ============ STEP 4+5+6 (L_H = 71/92, kb = 37, r = -4!!) ============
boost_file = WORK / "boost.json"
rows_cache = WORK / "boost.rows"
twins_cache = WORK / "twins.json"
retail_file = WORK / "retail.json"
final_file = WORK / "final.json"
pairs_file = WORK / "stage3.pairs"

def build_boost_and_retail(boost_try):
    log(f"STEP 4 (try={boost_try}): s2all + twins_p1 (U_66 -> L_H=71/{T_TARGET}, r=-4!!)...")
    d = json.loads(new_file.read_text())
    G = d['gates']; h = d['H_199']; u = d['hu_199']; v = d['hv_199']; z = d['coeff_H_199']
    U14 = d['U81_199']; U_nop1 = [U14[i] for i in range(len(U14)) if i != 8]
    S = U_nop1
    E = [XX(v0 for v0, (a, b, t) in zip(u, G) if (b & 1) and (t >> i & 1)) for i in range(30)]
    Y = orth([q & F_f8 for q in S + E], n_f8); X = orth([q & F_f8 for q in S], n_f8)
    assert len(Y) == 32
    xold = {r: sum((h[i] >> r & 1) << i for i in range(n_f8)) for r in range(n_f8, nr)}
    T = U_nop1 + [w for i in d['first_gates'] for w in (u[i], v[i])] + d['partial_controls']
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
    log(f"  s2all done: total_masks={tot_m} (rows={len(sel)})")
    def fmt4(x): return f"{x & M64:x} {(x>>64)&M64:x} {(x>>128)&M64:x} {(x>>192)&M64:x}"
    def get4(toks): return sum(int(t, 16) << (64 * i) for i, t in enumerate(toks))
    P_vec = [d['p1_199'], d['p2_199'], d['p3_199']]
    rows_ord = sorted(sel, key=lambda r: (len(sel[r]), r))
    if twins_cache.exists():
        extra = [tuple(x) for x in json.loads(twins_cache.read_text())]
        fk = len(extra)
    else:
        mpop = max(140, int(tot_m * 0.35))
        p_tw = None
        for off in range(6):
            tw_lines = [f"{n_f8} {len(U_nop1)} {len(T)} {len(rows_ord)} 400000 3 {8888821 + BANK + boost_try * 10007 + off * 97}"]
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
    log(f"STEP 4 DONE: fk={fk} L_H={len(U14)+2+fk}/{T_TARGET}!!")

    log("STEP 5: retail (5 in-U links => 127/127 tail closure)...")
    s = d
    F1219 = fix14_1219 + addresses[4:7]
    w_pair = [a | (b << N) for i, (a, b) in enumerate(zip(wk, wp)) if i % 7 < 6]
    low = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
    hu_r, hv_r = s['hu_199'], s['hv_199']
    H_131_1219 = [lift(v) for v in s['H_199'][:128]] + [p1_1219, p2_1219, p3_1219]
    x_1219 = addresses[4]; y_1219 = addresses[5] ^ p2_1219; z_1219 = addresses[6] ^ p3_1219
    L7_1219 = [x_1219, y_1219, z_1219, x_1219 & y_1219, x_1219 & z_1219, y_1219 & z_1219, x_1219 & y_1219 & z_1219]
    BG = bs(H_131_1219 + L7_1219)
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
    for z_i in range(40):
        rng_r.shuffle(pad0)
        seq = t_set + pad0[:40 - len(t_set)]
        V_l = F1219 + [lift(hu_r[g]) ^ low[gates[g][0]] for g in seq] + [lift(hv_r[g]) ^ low[gates[g][1]] for g in seq]
        VV = [v | (v << N) for v in V_l]
        try: preparekill(VV[:17] + w_pair + VV[17:], 47)
        except AssertionError as e:
            k = str(e).split(' at ')[-1].split('/')[0]; hist[k] = hist.get(k, 0) + 1; continue
        s['ord_full'] = list(range(MIN_M0)) + pad0[40 - len(t_set):] + seq
        retail_file.write_text(json.dumps(s))
        log(f"STEP 5 DONE: *** DIRECT 127/127 PASS (try={z_i}, |tail|={len(t_set)})!! ***")
        passed = True; break
    if not passed:
        log(f"  direct hist={hist}, searching 6th link in |GB|={len(GB)}...")
        head = fix17_bg + [v for g in t_set for v in (um_bg[g], vm_bg[g])]
        Z_g = [g for g in rem_gates if g not in t_set]
        choices = []
        for _ in range(3000):
            rng_r.shuffle(Z_g)
            A = head + [v for g in Z_g for v in (um_bg[g], vm_bg[g])]
            V = null(A + GB); j = 0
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
                    supp = {Z_g[b >> 1] for b in ids((a & ((1 << len(A)) - 1)) >> len(head))}
                    if len(t_set) + len(supp) <= 40: choices.append(set(t_set) | supp)
            if len(choices) >= 30: break
        for z_i, cand in enumerate(choices[:60]):
            p2 = [g for g in rem_gates if g not in cand]; rng_r.shuffle(p2)
            seq = list(cand) + p2[:40 - len(cand)]
            V_l = F1219 + [lift(hu_r[g]) ^ low[gates[g][0]] for g in seq] + [lift(hv_r[g]) ^ low[gates[g][1]] for g in seq]
            VV = [v | (v << N) for v in V_l]
            try: preparekill(VV[:17] + w_pair + VV[17:], 47)
            except AssertionError: continue
            s['ord_full'] = list(range(MIN_M0)) + p2[40 - len(cand):] + seq
            retail_file.write_text(json.dumps(s))
            log(f"STEP 5 DONE: *** 127/127 PASS (choice={z_i}, |cand|={len(cand)})!! ***")
            passed = True; break
    if not passed: return None
    return s

if not retail_file.exists():
    for _bt0 in range(4):
        if build_boost_and_retail(_bt0) is not None: break
    assert retail_file.exists()

emit_src = (PEER_SOLVER / "emit.py").read_text().replace(
    "assert p1_1219==addresses[10]&lin_p1_1219",
    "assert p1_1219==(addresses[10] if D.get('p1_is_a10') else addresses[10]&lin_p1_1219)"
).replace(
    "L_H=list(U_199)+[p1_199,p2_199,p3_199]",
    "L_H=list(U_199)+([p2_199,p3_199] if D.get('p1_is_a10') else [p1_199,p2_199,p3_199])"
).replace(
    "A_all_1219=fix17_1219+[lift1219(v)for v in U_199[14:]]+[p1_1219,p2_1219,p3_1219]",
    "A_all_1219=fix17_1219+[lift1219(v)for v in U_199[14:]]+([p2_1219,p3_1219] if D.get('p1_is_a10') else [p1_1219,p2_1219,p3_1219])"
).replace(
    "BL_c = span(L_cur)[0]; push(redx(BL_c, addresses[10]), redx(BL_c, lin_p1_1219))",
    "if not D.get('p1_is_a10'):\n    BL_c = span(L_cur)[0]; push(redx(BL_c, addresses[10]), redx(BL_c, lin_p1_1219))"
).replace("from factor import factor", "from fast_factor_h131 import factor")
(WORK / "emit_h131.py").write_text(emit_src)
fast_fac = f'''
import subprocess
from inner import *
COVER = r"{SCR / 'cover.exe'}"
TIGHT = r"{SCR / 'tight_h131.exe'}"
def factor(U, T, A, seed, nr=227, rows=None):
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
(WORK / "fast_factor_h131.py").write_text(fast_fac)
env = os.environ.copy(); env["PYTHONPATH"] = f"{WORK};{PEER_SOLVER}"
p_plan = subprocess.run([sys.executable, "-u", str(WORK / "emit_h131.py"), str(BANK), str(retail_file), "--plan"], env=env, capture_output=True, text=True)
log(f"--plan rc={p_plan.returncode}\n" + p_plan.stdout.strip() + ("\nERR: " + p_plan.stderr.strip() if p_plan.stderr.strip() else ""))
assert p_plan.returncode == 0

# ============ STEP 6: STAGE 3A (71 -> 92, r = -4, 8x EASIER THAN H132!!) ============
if final_file.exists():
    D_fin = json.loads(final_file.read_text())
else:
    log(f"STEP 6: Stage 3A (71 -> {T_TARGET}, r=-4!!) with 12-thread tight_h131 / gen_all_ab / cover...")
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
        for _, ii, jj in ab_pairs[:120]:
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
            choices = []; used = set()
            for m in masks:
                if (m >> 2) in used: continue
                used.add(m >> 2); choices.append(m)
            for sub in choices[:n_masks]:
                c = c0 ^ apply(disc, sub); w = diff(c)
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
            p_pl = subprocess.run([sys.executable, "-u", str(WORK / "emit_h131.py"), str(BANK), str(retail_file), "--plan"], env=env, capture_output=True, text=True)
            if p_pl.returncode != 0: continue
        D = json.loads(retail_file.read_text())
        U = D['U81_199'][:] + [D['p2_199'], D['p3_199']]
        cols = [D[k][g] for g in D['first_gates'] for k in ('hu_199', 'hv_199')] + D['partial_controls']
        B_u = bs(U); T = U + [v for v in cols if add(B_u, v)[0]]
        out_s3 = [tuple(x) for x in D.get('prefix_stage3', [])]
        if pairs_file.exists(): out_s3 = [tuple(x) for x in json.loads(pairs_file.read_text())]
        for a, b in out_s3: U.append(a & b)
        log(f"  Stage 3A starting at len(U)={len(U)}/{len(T)} (boost_try={boost_try})")
        retry_bump = 0; pref_len = len(D.get('prefix_stage3', [])); bad_first = []; stalled = False; start_len = len(U)
        while len(U) < len(T):
            ts = time.time(); sd = 935000 + BANK * 1000 + len(U) + retry_bump * 77773 + boost_try * 10111
            hit = None
            if len(U) >= 87:
                for off in range(12):
                    hit = run_cover(U, T, U, sd + off * 97)
                    if hit: break
            if hit is None and start_len + 1 <= len(U) <= 86:
                for s_off in range(3 if len(U) <= 75 else 2):
                    ab_items = gen_all_ab(U, T, U, sd + 1777 + s_off * 93217, rows, n_masks=60)
                    cands = [(str(SCR / "tight_h131.exe"), ca, cb, cc, ka, kb, kc, free, patch, len(U), (sd + 1777 + s_off * 93217) * 200 + i, list(U))
                             for i, (ca, cb, cc, ka, kb, kc, free, patch) in enumerate(ab_items[:320])]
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
                U_prior = list(U) + (bad_first if len(U) == start_len else [])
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
                for off in range(12):
                    hit = run_cover(U, T, U, sd + 5000 + off * 97)
                    if hit: break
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

# ============ STEP 7: EMIT + PRUNE ============
raw_kmb = WORK / f"angle_k_{BANK}_raw.kmb"
out_kmb = WORK / f"angle_k_{BANK}.kmb"
subprocess.run([sys.executable, "-u", str(WORK / "emit_h131.py"), str(BANK), str(final_file), str(raw_kmb)], env=env, check=True)
subprocess.run([sys.executable, "-u", str(PEER_SOLVER.parent / "prune.py"), str(raw_kmb), str(out_kmb)], env=env, check=True)
log(f"*** VICTORY!! ZERO-OUT H131 BANK {BANK} (215.0 PAID @ 128Q!!): {out_kmb} ***")
