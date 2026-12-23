"""Bank 0 227.125 paid @ 128Q (T_0=86, T=89, 33 full first gates, N_RESTORE=2, terminal9)!
Starts directly from peer's verified (U_19, T_83) in search0/run_0/hits.json,
skips the wasted (19,83)->(20,84) step, and runs (19,83)->(21,84)->(23,85)->(25,86)->(65,86)!
"""
import sys, os, random, time, subprocess, json, itertools, hashlib, tempfile
from pathlib import Path

PEER_S0 = Path(r'C:\Users\81808\.openclaw\gvqcc\research\peer_3084p125_src\search0')
PEER_B0 = Path(r'C:\Users\81808\.openclaw\gvqcc\research\peer_3084p125_src\bank0')
PEER_DUAL = Path(r'C:\Users\81808\.openclaw\gvqcc\research\peer_3099p5_src\dual')
sys.path.insert(0, str(PEER_B0))
sys.path.insert(0, str(PEER_DUAL))
os.environ["ANGLE_PARENT"] = r'C:\Users\81808\.openclaw\gvqcc\research\candidate_3084p125_base'

from inner import *
from adapt import augment
from rebuild import NativeKMB, Op, preparekill, bits, lin, span, redx, one, cx, cz, transpose, word, addresses, M as M1219
import terminal9
import kickmix as km

SCR = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch')
COLL_EXE = str(SCR / 'collision.exe')
TARGET_EXE = str(SCR / 'target_step_omp.exe')
BOOT_EXE = str(SCR / 'boot_avx2.exe')
S2ALL_EXE = str(SCR / 's2all.exe')
COVER_EXE = str(SCR / 'cover.exe')
FIBER_EXE = str(SCR / 'fiber.exe')

CASE = int(sys.argv[1]) if len(sys.argv) > 1 else 0
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 1
cache = SCR / f'b0_227p125_c{CASE}_s{SEED}'
cache.mkdir(exist_ok=True)
t0 = time.time()
def log(*a): print(f"B0-227(c{CASE}) [{time.time()-t0:6.1f}s]", *a, flush=True)

N = 1219; MALL = (1 << N) - 1; BANK = 0
wk = getwords(BANK); wp = getwords(BANK - 1)
dk = [wk[i] ^ wp[i] for i in range(35)]
data30 = [dk[i] for i in range(35) if i % 7 < 6]
tags = [wk[i*7 + 5] ^ wk[i*7 + 6] for i in range(5)]
a_bits = [sum(((a >> b) & 1) << a for a in range(N)) for b in range(11)]
p1_1219 = a_bits[10] & (MALL ^ tags[0])
p2_1219 = p1_1219 & a_bits[5]
p3_1219 = p1_1219 & a_bits[6]

D_seed = json.loads((PEER_S0 / 'run_0' / 'seed.json').read_text())
hits = json.loads((SCR / 'b0_227p125_hits.json').read_text())
first_gates, GG_init = hits[CASE]
assert len(first_gates) == 33

rm = {}
for a in range(N):
    hi = a & ~((1 << 4) | (1 << 5) | (1 << 6))
    v1 = (p1_1219 >> a) & 1; v2 = (p2_1219 >> a) & 1; v3 = (p3_1219 >> a) & 1
    lo = ((a >> 4) & 1) | ((((a >> 5) & 1) ^ v2) << 1) | ((((a >> 6) & 1) ^ v3) << 2)
    rm.setdefault((hi, v1, v2, v3), {})[lo] = a
sorted_items = sorted(rm.items(), key=lambda it: ({8: 0, 4: 1, 2: 2, 1: 3}[len(it[1])], it[0]))
rows = [d for _, d in sorted_items]
nr = len(rows); n_f8, n_s4 = 132, 4; n_136 = 136
M132 = (1 << n_f8) - 1; M136 = (1 << n_136) - 1

def to_rows(v1219, m_rows): return sum((((v1219 >> rows[r][0]) & 1) << r) for r in range(m_rows))
def lift1219(v211):
    out = 0
    for r in range(nr):
        if (v211 >> r) & 1:
            for a in rows[r].values(): out |= (1 << a)
    return out

fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
fix14_f8 = [to_rows(v, n_f8) for v in fix14_1219]
fix14_136 = [to_rows(v, n_136) for v in fix14_1219]
fix14_211 = [to_rows(v, nr) for v in fix14_1219]
assert D_seed['fix14_211'] == fix14_211
p1_211 = to_rows(p1_1219, nr); p2_211 = to_rows(p2_1219, nr); p3_211 = to_rows(p3_1219, nr)

gates = [tuple(g) for g in D_seed['gates']]
coeff_L = D_seed['coeff_L']
hu_f8 = D_seed['hu_f8']; hv_f8 = D_seed['hv_f8']; coeff_H_f8 = D_seed['coeff_H_f8']
x_s4 = {int(k): v for k, v in D_seed['x_s4'].items()}
tms = [g[2] for g in gates]
lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]

def ext136(v_f8):
    v = v_f8
    for r in range(n_f8, n_136):
        if (v_f8 & x_s4[r]).bit_count() & 1: v |= (1 << r)
    return v

H_136 = [ext136(1 << i) for i in range(n_f8)]
hu_136 = [ext136(hu_f8[i]) for i in range(94)]
hv_136 = [ext136(hv_f8[i]) for i in range(94)]
E_lo = {1: [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if ((t >> j) & 1) and ((pv >> 0) & 1)) for j in range(30)]}
E1_136 = [ext136(E_lo[1][j]) for j in range(30)]
P_H136 = orth(H_136, n_136)
BH136 = {v: (w, 0) for v, (w, _) in bs(H_136).items()}
FF = [v for i in first_gates for v in (hu_136[i], hv_136[i])]
assert len(FF) == 66

def call_target_step(U_vecs, P_checks, Q_checks, n_bits, max_trials=5000000, seed=42, pair=False):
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
    exe = COLL_EXE if pair else (BOOT_EXE if (d <= 41 and m <= 64) else TARGET_EXE)
    p = subprocess.run([exe], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    toks = p.stdout.decode().strip().split()
    if len(toks) < 4: return None
    if pair: return tuple(int(x, 16) for x in toks)
    return (int(toks[0], 16) | (int(toks[1], 16) << 64)), (int(toks[2], 16) | (int(toks[3], 16) << 64))

rng = random.Random(SEED * 21275 + CASE * 313)

# Stage 1: (19, 83) -> (21, 84) -> (23, 85) -> (25, 86) -> (63, 86)!!
ck_pair = cache / 'pair86.json'
if ck_pair.exists():
    U136, G136, P86 = json.loads(ck_pair.read_text())
    log(f"Loaded cached {ck_pair}: len(U)={len(U136)}, rk={rank(U136+FF)}")
else:
    U0 = list(fix14_136); G0 = []
    for x, y, z in GG_init:
        p = apply(U0, x) & apply(U0, y)
        assert p == z
        U0.append(p); G0.append((x, y, p))
    log(f"Start from hits[{CASE}]: len(U)={len(U0)}, rk(U+FF)={rank(U0+FF)} -> target T_0=86 (T=89)!")
    # Reach (24, 85) first and cache it so retrying (24,85)->(26,86)->(63,86) is instant!
    ck_24 = cache / 'u24_85.json'
    if ck_24.exists():
        U24, G24 = json.loads(ck_24.read_text())
        log(f"Loaded cached (24, 85): len(U)={len(U24)}, rk={rank(U24+FF)}")
    else:
        U24 = None
        for tr0 in range(30):
            U = list(U0); G = list(G0)
            while rank(U + FF) < 85:
                P = orth(U + FF, n_136)
                res = call_target_step(U, P + [0]*(64 - len(P)) + P_H136, orth(U + E1_136, n_136)[:60], n_136, 40000000, rng.getrandbits(48), True)
                if res is None: break
                a, b, c, d = res
                for x, y in ((a, b), (c, d)):
                    p = apply(U, x) & apply(U, y)
                    assert rank(U + E1_136 + [p]) == len(U) + 31 and ext136(p & M132) == p
                    U.append(p); G.append((x, y, p))
                log(f"  tr0={tr0} pair -> len(U)={len(U)}, rk={rank(U+FF)}")
            if rank(U + FF) == 85:
                U24, G24 = U, G
                ck_24.write_text(json.dumps([U24, G24]))
                break
        assert U24 is not None, "Failed to reach (24, 85)!"

    # Now iterate (24, 85) -> (26, 86) -> (63, 86) using boot_avx2.exe!
    U136 = None
    for tr in range(40):
        U = list(U24); G = list(G24)
        P = orth(U + FF, n_136)
        res = call_target_step(U, P + [0]*(64 - len(P)) + P_H136, orth(U + E1_136, n_136)[:60], n_136, 40000000, rng.getrandbits(48), True)
        if res is None: continue
        a, b, c, d = res
        for x, y in ((a, b), (c, d)):
            p = apply(U, x) & apply(U, y)
            U.append(p); G.append((x, y, p))
        assert rank(U + FF) == 86
        P86 = orth(U + FF, n_136)
        log(f"  tr={tr}: hit ({len(U)}, 86)! Testing d={len(U)} -> 63 (m={len(P86)})...")
        ok_g = True
        while len(U) < 63:
            d = len(U)
            mt = 1 << max(20, min(25, 53 - d))
            res = None
            for _rp in range(8 if d >= 27 else 2):
                res = call_target_step(U, P86, orth(U + E1_136, n_136)[:60], n_136, mt, rng.getrandbits(48))
                if res: break
            if not res: log(f"    miss at d={d}"); ok_g = False; break
            x, y = res; p = apply(U, x) & apply(U, y)
            assert rank(U + E1_136 + [p]) == len(U) + 31 and ext136(p & M132) == p
            U.append(p); G.append((x, y, p))
            if d < 30 or d % 10 == 9: log(f"    growth len(U)={len(U)}")
        if ok_g:
            U136, G136 = U, G
            ck_pair.write_text(json.dumps([U136, G136, P86]))
            break
    assert U136 is not None, "Failed to grow (26, 86) -> (63, 86)!"

log(f"Stage 1 DONE: len(U)={len(U136)}, rk(U+FF)={rank(U136+FF)} == 86 (T=89)!!")

# Stage 2: 5-link Domino chain in rem_gates (61 gates) + grow U to 65 + S2 (all 75 rows)!
rem_gates = [i for i in range(94) if i not in first_gates]
fix17_g_f8 = list(fix14_f8) + [1 << 134, (1 << 135) | (1 << 132), (1 << 136) | (1 << 133)]
cols_rem = list(fix17_g_f8) + [w for g in rem_gates for w in (hu_f8[g] | (pt2L7(gates[g][0]) << 134), hv_f8[g] | (pt2L7(gates[g][1]) << 134))]
M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))
U_f8_base = [u & M132 for u in U136] + E_lo[1]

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
    for f in range(n_vars):
        if f in piv_set: continue
        v = 1 << f
        for c, (r, _) in rref.items():
            if (r >> f) & 1: v |= (1 << (c - 1))
        nulls.append(v)
    return x0, nulls

def eval_vec(xv):
    hu = sum((((hu_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    hv = sum((((hv_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    cH = sum((((coeff_H_f8[j] & xv).bit_count() & 1) << j) for j in range(30))
    return hu, hv, cH

def call_solve_s2(U_free, hv_K_list, cH_K_list, x0, tgt0):
    hu0, hv0, cH0 = eval_vec(x0)
    U_eval = [eval_vec(u) for u in U_free]
    M64 = (1 << 64) - 1
    lines = [f"{len(U_free)} {len(hv_K_list)} 1 1"]
    lines.append(f"{tgt0:x} {hu0 & M64:x} {hu0 >> 64:x} {hv0 & M64:x} {hv0 >> 64:x} {cH0:x}")
    lines.append(" ".join(f"{t:x}" for t in tms))
    for hu, hv, cH in U_eval: lines.append(f"{hu & M64:x} {hu >> 64:x} {hv & M64:x} {hv >> 64:x} {cH:x}")
    for hv, cH in zip(hv_K_list, cH_K_list): lines.append(f"{hv & M64:x} {hv >> 64:x} {cH:x}")
    p = subprocess.run([S2ALL_EXE], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    return [tuple(int(x, 16) for x in row.split()) for row in p.stdout.decode().splitlines()]

def find_link(cur_136, cur_211, tail_set, n_iters=60):
    prods_136 = []; prods_211 = []; Bp = bs(cur_136)
    for i in range(len(cur_136)):
        for j in range(i):
            v136 = cur_136[i] & cur_136[j]
            if red(Bp, v136)[0]: add(Bp, v136); prods_136.append(v136); prods_211.append(cur_211[i] & cur_211[j])
    B_t = dict(BH136); Q_f8 = []; Q_211 = []
    B_ex = bs([v & M132 for v in cur_136])
    for idx, v in enumerate(prods_136):
        r, cm = red(B_t, v, 1 << idx, add=True)
        if r == 0:
            vf = apply(prods_136, cm) & M132
            if red(B_ex, vf)[0]: add(B_ex, vf); Q_f8.append(vf); Q_211.append(apply(prods_211, cm))
    B_both = {}; deps = []
    for idx, v in enumerate(cols_rem):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vf in enumerate(Q_f8):
        r, cm = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
        if r == 0: deps.append(cm)
    out_i = [i for i, g in enumerate(rem_gates) if g not in tail_set]
    in_i = [i for i, g in enumerate(rem_gates) if g in tail_set]
    out_m = sum((3 << (17 + 2 * i)) for i in out_i)
    best_add = 99; best_c = {}
    for it in range(n_iters):
        p1s = list(out_i); rng.shuffle(p1s); p2s = list(in_i); rng.shuffle(p2s)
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
                m = (vi & out_m) >> 17; aw = ((m | (m >> 1)) & M_EV).bit_count()
                if aw <= best_add + 2: best_c[vi >> len(cols_rem)] = (aw, vi)
                if aw < best_add: best_add = aw
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_rem)) == 0: continue
                m = (vij & out_m) >> 17; aw = ((m | (m >> 1)) & M_EV).bit_count()
                if aw <= best_add + 2: best_c[vij >> len(cols_rem)] = (aw, vij)
                if aw < best_add: best_add = aw
    out = []
    for aw, cm in sorted(best_c.values(), key=lambda x: x[0])[:15]:
        qm = cm >> len(cols_rem); vf = apply(Q_f8, qm); v211 = apply(Q_211, qm)
        gs = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
        if not red(bs(U_f8_base + [v & M132 for v in cur_136]), vf)[0]: continue
        out.append((aw, vf, v211 & M136, v211, gs))
    return out

ck_s2 = cache / 's2.json'
if ck_s2.exists():
    U65_gates, sols_raw, xp_raw, links_211, t_chain = json.loads(ck_s2.read_text())
    sols = {int(k): v for k, v in sols_raw.items()}
    xp = {int(k): v for k, v in xp_raw.items()}
    log(f"Loaded cached {ck_s2}: |U|={14+len(U65_gates)}, |links|={len(links_211)}, |t_chain|={len(t_chain)}")
else:
    solved_s2 = False
    for tr_c in range(30):
        a136 = list(fix14_136); b211 = list(fix14_211); tset = set(); links_f8 = []; links_211 = []
        ok_c = True
        for li in range(5):
            cs = find_link(a136, b211, tset, 70 if li < 2 else 45)
            if not cs: ok_c = False; break
            pick = cs[0] if tr_c == 0 else cs[rng.randrange(min(3, len(cs)))]
            aw, vf, v136, v211, gs = pick
            a136.append(v136); b211.append(v211); tset |= gs; links_f8.append(vf); links_211.append(v211)
        if not ok_c or len(tset) > 37: continue
        # Grow U 63 -> 65 avoiding links!
        LL = list(U136); GG = list(G136)
        extra_136 = [v & M136 for v in links_211]
        while len(LL) < 65:
            q = orth(LL + E1_136 + extra_136, 136)[:60]
            res = call_target_step(LL, P86, q, 136, 500000, rng.getrandbits(48))
            if not res: break
            a, b = res; p = apply(LL, a) & apply(LL, b)
            LL.append(p); GG.append((a, b, p))
        if len(LL) < 65: continue
        U_use = list(fix14_211)
        for a, b, _ in GG: U_use.append(apply(U_use, a) & apply(U_use, b))
        U_f8_loc = [u & M132 for u in U_use]
        log(f"5-link tr={tr_c}: |t|={len(tset)}, |U|={len(U_use)} -> solving S2...")
        K_hv_s2 = orth(U_f8_loc + hu_f8 + links_f8, n_f8)
        hv_K_s2 = [sum((((hv_f8[i] & e).bit_count() & 1) << i) for i in range(94)) for e in K_hv_s2]
        cH_K_s2 = [sum((((coeff_H_f8[j] & e).bit_count() & 1) << j) for j in range(30)) for e in K_hv_s2]
        sols = {}; xp = dict(x_s4); ok = True
        for r in range(n_136, nr):
            d = rows[r]; a0 = d[0]
            A = list(U_f8_loc) + links_f8
            b = [((v >> r) & 1) for v in U_use] + [((v >> r) & 1) for v in links_211]
            if len(d) == 2:
                for j in range(30):
                    A.append(E_lo[1][j])
                    b.append(((data30[j] >> d[1]) & 1) ^ ((data30[j] >> a0) & 1) ^ ((coeff_L >> (7 * j)) & 1))
            x0, nulls = solve_gf2(A, b, n_f8)
            if x0 is None: ok = False; break
            Bk = bs(K_hv_s2); U_free = [nv for nv in nulls if red(Bk, nv)[0] != 0 and add(Bk, nv)[0]]
            tgt0 = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
            res = call_solve_s2(U_free, hv_K_s2, cH_K_s2, x0, tgt0)
            if not res: log(f"  tr={tr_c} S2 miss at row {r}"); ok = False; break
            sols[r] = [x0 ^ apply(U_free, m) ^ apply(K_hv_s2, cm) for m, cm in res]
            xp[r] = sols[r][0]
            if (r - n_136) % 25 == 24 or r == nr - 1: log(f"  S2 row {r}/{nr-1}: {len(res)} sols")
        if ok:
            U65_gates = GG; t_chain = sorted(tset)
            ck_s2.write_text(json.dumps([U65_gates, sols, xp, links_211, t_chain]))
            solved_s2 = True; break
    assert solved_s2, "S2 failed!"

U_use = list(fix14_211)
for a, b, _ in U65_gates: U_use.append(apply(U_use, a) & apply(U_use, b))
TT = [v & M136 for v in U_use] + FF
U_ext, G_ext, xp = augment(U_use, U65_gates, TT, n_136, xp, sols, max_steps=500, seed=314)
log(f"augment: {len(U_use)} -> {len(U_ext)}, |t_chain|={len(t_chain)}")

def ext211(v_f8):
    v = v_f8
    for rp in range(n_f8, nr):
        if (v_f8 & xp[rp]).bit_count() & 1: v |= (1 << rp)
    return v

H_211_c = [ext211(1 << rf) for rf in range(n_f8)] + [p1_211, p2_211, p3_211]
hu_211_c = [ext211(hu_f8[i]) for i in range(94)]
hv_211_c = [ext211(hv_f8[i]) for i in range(94)]
coeff_H_211_c = [ext211(coeff_H_f8[j]) for j in range(30)]

p2_12, p3_12 = lift1219(p2_211), lift1219(p3_211)
x_12, y_12, z_12 = addresses[4], addresses[5] ^ p2_12, addresses[6] ^ p3_12
L7_12 = [x_12, y_12, z_12, x_12 & y_12, x_12 & z_12, y_12 & z_12, x_12 & y_12 & z_12]
fix17_12 = [lift1219(v) for v in fix14_211] + [addresses[4], addresses[5], addresses[6]]
fix12 = fix17_12[:9] + fix17_12[14:]
um_c12 = [lift1219(hu_211_c[i]) ^ XX(L7_12[b] for b in ids(pt2L7(gates[i][0]))) for i in range(94)]
vm_c12 = [lift1219(hv_211_c[i]) ^ XX(L7_12[b] for b in ids(pt2L7(gates[i][1]))) for i in range(94)]

H_basis_211 = []; BH211 = {}
for v in H_211_c:
    if add(BH211, v)[0]: H_basis_211.append(v)
BG142 = {}
for idx, v in enumerate([lift1219(vh) for vh in H_basis_211] + L7_12):
    assert add(BG142, v, 1 << idx)[0]
to_g = lambda v: red(BG142, v)[1]
def intersect_g(S1, S2): return orth(orth(S1, 142) + orth(S2, 142), 142)
def complete(X, Y):
    B = bs(X); return X + [t for t in Y if add(B, t)[0]]

fix12_g = [to_g(x) for x in fix12]; tag_g = [to_g(t) for t in tags]; fix17_g = [to_g(x) for x in fix17_12]
L7g = [to_g(t) for t in L7_12]; p1g, p2g, p3g = to_g(p1_1219), to_g(p2_1219), to_g(p3_1219)
um_g = [to_g(v) for v in um_c12]; vm_g = [to_g(v) for v in vm_c12]
controls = lambda gs: [w for i in gs for w in (um_g[i], vm_g[i])]

# Stage 3: 6th link + |tk|=38 + terminal9 + N_RESTORE=2 streaming width <= 94!!
HH = [ext211(1 << rf) for rf in range(n_f8)] + [p2_211, p3_211]
HH0 = bs(HH)
C_6 = fix14_211 + [p1_211] + links_211
B6 = bs(C_6)
Q6 = [v & w for i, v in enumerate(C_6) for w in C_6[:i] if add(B6, v & w)[0]]
ker6 = null([red(HH0, v)[0] for v in Q6])
GB6 = [to_g(lift1219(apply(Q6, m))) for m in ker6]

head = fix17_g + [v for g in t_chain for v in (um_g[g], vm_g[g])]
Z = [g for g in rem_gates if g not in t_chain]
options = set()
for it in range(130):
    rng.shuffle(Z)
    A = head + [v for g in Z for v in (um_g[g], vm_g[g])]
    V = null(A + GB6); j = 0
    for idx in range(len(head), len(A)):
        for h in range(j, len(V)):
            if (V[h] >> idx) & 1:
                V[j], V[h] = V[h], V[j]
                for x in range(len(V)):
                    if x != j and ((V[x] >> idx) & 1): V[x] ^= V[j]
                j += 1; break
    for m, v in enumerate(V):
        for y in [0] + V[:m]:
            a = v ^ y
            if not (a >> len(A)): continue
            mask = (a & ((1 << len(A)) - 1)) >> len(head)
            supp = frozenset(Z[b // 2] for b in ids(mask))
            if len(t_chain) + len(supp) <= 38: options.add(frozenset(t_chain) | supp)

log(f"Found {len(options)} 6th-link tail options <= 38!")
L_H_p1 = [v[0] for v in bs([ext211(x & M132) for x in TT] + [p1_211, p2_211, p3_211]).values()]
assert len(L_H_p1) == 89
hi0 = complete(fix12_g, [to_g(lift1219(v)) for v in L_H_p1])
assert len(hi0) == 92
K_p1 = fix12_g + [p1g, p2g, p3g]

def verify_stream_r2(ord_full, n_tail):
    cut = 94 - n_tail
    if rank(hi0 + L7g + controls(ord_full[:cut])) != 142: return None
    need0 = K_p1 + L7g[3:] + controls(ord_full[:cut])
    shared = intersect_g(hi0, need0)
    base = complete(fix12_g, K_p1 + shared)
    rec_idx = next((c for c in itertools.combinations(range(5), 2) if len(bs(base + [tag_g[i] for i in c])) == len(base) + 2), None)
    if rec_idx is None: return None
    gone = [tag_g[i] for i in rec_idx]
    keep = complete(base + gone, hi0); keep = base + keep[len(base) + len(gone):]
    L_G = keep + L7g[3:]
    if len(L_G) > 94: return None
    peak = len(L_G)
    def sim_ret(rem_list):
        nonlocal L_G
        if len(rem_list) < n_tail: return True
        need = list(fix17_g) + [p1g] + controls(rem_list)
        new_LG = complete(fix12_g, intersect_g(L_G, need))
        if len(rem_list) > n_tail:
            while len(new_LG) < min(92, len(L_G)):
                z = next((w for w in L_G if red(bs(new_LG), w)[0] and len(bs(new_LG + [w] + gone)) == len(new_LG) + 1 + len(gone)), None)
                if z is None: break
                new_LG.append(z)
        if len(bs(new_LG + gone)) != len(new_LG) + len(gone): return False
        L_G = new_LG; return True
    if not sim_ret(ord_full[33:]): return None
    for idx_k in range(33, 94):
        if idx_k == cut:
            for i in rec_idx: L_G.append(tag_g[i])
            peak = max(peak, len(L_G))
            if peak > 94: return None
        gi = ord_full[idx_k]
        BT = bs(L_G); ag = [v for v in (um_g[gi], vm_g[gi]) if red(BT, v)[0] and add(BT, v)[0]]
        if ag:
            L_G = L_G + ag; peak = max(peak, len(L_G))
            if peak > 94: return None
        if not sim_ret(ord_full[idx_k + 1:]): return None
    return (rec_idx, peak, len(L_G)) if len(L_G) <= 94 else None

win = None
for cand in sorted(options, key=len):
    pad = [g for g in rem_gates if g not in cand]
    for z_try in range(40):
        rng.shuffle(pad)
        tk = sorted(list(cand) + pad[:38 - len(cand)])
        L_end = complete(fix12 + tags + [p1_1219], [w for g in tk for w in (um_c12[g], vm_c12[g])])
        if len(L_end) > 94: continue
        try:
            W_test = [None] + list(range(1, len(L_end)))
            terminal9.generate(L_end, W_test, p1_1219, addresses[4], addresses[5], addresses[6])
        except AssertionError:
            continue
        # terminal9 PASSED! Now verify N_RESTORE=2 streaming!
        out_mid = [g for g in rem_gates if g not in tk]
        for tr in range(100):
            mid = list(out_mid); rng.shuffle(mid)
            ord_full = list(first_gates) + mid + tk
            r = verify_stream_r2(ord_full, len(tk))
            if r is not None:
                rec_idx, peak, end_w = r
                log(f"*** JACKPOT!! N_RESTORE=2 + TERMINAL9 PASS!! peak={peak}<=94, end={end_w}<=94, rec={rec_idx} -> BANK 0 = 227.125 PAID -> TOTAL = 3,083.125 PAID!! ***")
                win = (ord_full, len(tk), list(rec_idx))
                break
        if win: break
    if win: break

assert win is not None, "No N_RESTORE=2 + terminal9 schedule found!"
ord_full, N_TAIL, rec_idx = win

# Stage 4: Compute Stage 3A (U_ext + [p1, p2, p3] -> T_89) using our compiled fiber.exe + cover.exe!
def vec_to_hex4(v):
    M64 = (1 << 64) - 1
    return " ".join(f"{(v >> (64 * j)) & M64:x}" for j in range(4))
def hex4_to_vec(toks):
    return sum(int(toks[j], 16) << (64 * j) for j in range(4))

def call_cover(U_list, T_list, A_list, seed=1, max_rounds=400, slack=7, max_log=24):
    U_b = [v[0] for v in bs(U_list).values()]
    T_b = [v[0] for v in bs(T_list).values()]
    A_b = [v[0] for v in bs(A_list).values()]
    lines = [f"{nr} {len(U_b)} {len(T_b)} {len(A_b)} {seed}"]
    lines.extend(vec_to_hex4(v) for v in U_b + T_b + A_b)
    p = subprocess.run([COVER_EXE, str(max_rounds), str(slack), str(max_log)], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    toks = p.stdout.decode().strip().split()
    return (hex4_to_vec(toks[:4]), hex4_to_vec(toks[4:8])) if len(toks) >= 8 else None

def _sys_mod(U, m, v):
    R = {}; nulls = []
    for x in U:
        z, c = add(R, m & x, x)
        if not z: nulls.append(c)
    z, c = red(R, m & v)
    return None if z else (nulls, c)

def factor_grouped(U, T, A, seed):
    full = (1 << len(rows)) - 1; rng_f = random.Random(seed)
    collect = {}
    for i, row in enumerate(rows):
        collect.setdefault(next(iter(row.values())) & ~0x70, []).append(i)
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
    J, K = split(U); Q, R = split(T)
    if len(J) < 2: return None
    BA = bs(A); count = 1 << len(J); yield_a = [J[0]]
    by_pairs = [g for g in groups if g.bit_count() == 2]
    if count > 4:
        order_a = [apply(J, v) for v in rng_f.sample(range(4, count), min(count - 4, 96))]
        order_a.sort(key=lambda v: sum(bool(g & diff(v)) for g in by_pairs))
        yield_a += order_a
    ci_idx = 0
    for attempt, a in enumerate(yield_a):
        b = J[1]; u, v = diff(a), diff(b)
        dep = {}; disc = []
        for g in [u & g for g in groups] + [v & g for g in groups]: add(dep, g)
        for q in Q:
            r, m = add(dep, diff(q), q)
            if not r: disc.append(m)
        res, c0 = red(dep, u & v)
        if res: continue
        groups2 = [g for g in by_pairs if (g & u) and not (g & v)]
        masks = rng_f.sample(range(1 << len(disc)), min(1 << len(disc), 96))
        masks.sort(key=lambda m: sum(bool(g & diff(c0 ^ apply(disc, m))) for g in groups2))
        for sub in masks[:10 if attempt == 0 else 3]:
            c = c0 ^ apply(disc, sub); w = diff(c)
            ma = mb = mc = va = vb = vc = 0
            for g in groups:
                dg, eg, fg = g & u, g & v, g & w
                if not dg and not eg: continue
                opts = [(i, j) for i in (0, 1) for j in (0, 1) if (dg & eg) ^ (-i & eg) ^ (-j & dg) == fg]
                i, j = rng_f.choice(opts)
                if eg or j: ma |= g; va |= dg ^ (-i & g)
                if dg or i: mb |= g; vb |= eg ^ (-j & g)
                mc |= g; vc |= fg ^ (-(i & j) & g)
            ka = _sys_mod(K, ma, a ^ va); kb = _sys_mod(K, mb, b ^ vb); kc = _sys_mod(R, mc, c ^ vc)
            if not ka or not kb or not kc: continue
            ka, aa = ka; kb, bb = kb; kc, cc = kc
            ca, cb, cc = a ^ aa, b ^ bb, c ^ cc
            if not red(BA, cc)[0] and all(not red(BA, x)[0] for x in kc): continue
            free = full ^ mc
            for g in groups:
                if not (g & mc): free &= ~(g ^ (g & -g))
            inp = f"{len(ka)} {len(kb)} {len(kc)} {len(A)} {seed * 200 + ci_idx}\n" + "\n".join(map(vec_to_hex4, [ca, cb, cc, free] + ka + kb + kc + A)) + "\n"
            ci_idx += 1
            p = subprocess.run([FIBER_EXE], input=inp, text=True, capture_output=True)
            if p.returncode == 2: continue
            p.check_returncode()
            toks = p.stdout.split()
            return hex4_to_vec(toks[:4]), hex4_to_vec(toks[4:8])
    return None

L_H = list(U_ext) + [p1_211, p2_211, p3_211]
T_basis = [v[0] for v in bs(L_H + [v for i in first_gates for v in (hu_211_c[i], hv_211_c[i])]).values()]
assert len(T_basis) == 89
log(f"Stage 3A: growing {len(L_H)} -> {len(T_basis)}")
stage3 = []
while len(L_H) < len(T_basis):
    res = factor_grouped(L_H, T_basis, L_H, 825000 + len(L_H)) if len(L_H) <= 80 else None
    if res is None: res = call_cover(L_H, T_basis, L_H, seed=2000 + len(L_H), max_rounds=400, slack=7, max_log=23)
    if res is None: res = factor_grouped(L_H, T_basis, L_H, 925000 + len(L_H))
    if res is None: res = call_cover(L_H, T_basis, L_H, seed=9000 + len(L_H), max_rounds=1000, slack=8, max_log=25)
    assert res is not None, f"Stage 3A failed at {len(L_H)}"
    vx, vy = res; L_H.append(vx & vy); stage3.append([vx, vy])
    log(f"  Stage 3A: {len(L_H)}/89")

# Stage 4B: Stream Stage 3B with cover.exe -> build D['stream']!
def from_g_H(c142): assert (c142 >> 135) == 0; return apply(H_basis_211, c142)
def pure_H_of_LG(LG_list):
    B_top = {}; res_211 = []
    for idx, c in enumerate(LG_list):
        top = c >> 135
        if top == 0: res_211.append(from_g_H(c))
        else:
            r, cm = red(B_top, top, 1 << idx, add=True)
            if r == 0: res_211.append(from_g_H(apply(LG_list, cm)))
    return res_211

cut = 94 - N_TAIL
need0 = K_p1 + L7g[3:] + controls(ord_full[:cut])
shared = intersect_g(hi0, need0)
base = complete(fix12_g, K_p1 + shared)
gone = [tag_g[i] for i in rec_idx]
keep = complete(base + gone, hi0); keep = base + keep[len(base) + len(gone):]
L_G = keep + L7g[3:]
A_H = list(L_H)
stream_ops = []

def do_ret(rem_list):
    global L_G
    if len(rem_list) < N_TAIL: return
    need = list(fix17_g) + [p1g] + controls(rem_list)
    new_LG = complete(fix12_g, intersect_g(L_G, need))
    while len(rem_list) > N_TAIL and len(new_LG) < min(92, len(L_G)):
        z = next(w for w in L_G if red(bs(new_LG), w)[0])
        new_LG.append(z)
    assert len(new_LG) + len(gone) == len(bs(new_LG + gone))
    L_G = new_LG

do_ret(ord_full[33:])
for idx_k in range(33, 94):
    if idx_k == cut:
        assert len(A_H) == 135
        for i in rec_idx: L_G.append(tag_g[i])
        assert len(L_G) <= 94
    gi = ord_full[idx_k]
    BT = bs(L_G); ag = [v for v in (um_g[gi], vm_g[gi]) if red(BT, v)[0] and add(BT, v)[0]]
    if ag:
        Target_G = list(L_G) + ag
        assert len(Target_G) <= 94
        Target_H = pure_H_of_LG(Target_G)
        before = len(L_G)
        prescribed = complete(A_H, Target_H)[len(A_H):]
        while len(L_G) < len(Target_G):
            LH_cur = pure_H_of_LG(L_G)
            res = call_cover(LH_cur, Target_H, A_H, seed=700000 + idx_k * 10 + len(L_G) - before, max_rounds=400, slack=7, max_log=23)
            if res is None: res = call_cover(LH_cur, Target_H, A_H, seed=900000 + idx_k * 10 + len(L_G) - before, max_rounds=1000, slack=8, max_log=25)
            assert res is not None, f"Stage 3B failed at idx_k={idx_k}"
            vx, vy = res; vp = vx & vy
            cg = to_g(lift1219(vp))
            L_G.append(cg); A_H.append(vp); stream_ops.append([vx, vy])
        L_G = L_G[:before] + [to_g(lift1219(va)) for va in prescribed]
    do_ret(ord_full[idx_k + 1:])
    if (idx_k - 33) % 10 == 0 or idx_k == 93:
        log(f"  Stage 3B {idx_k+1}/94: len(L_G)={len(L_G)}, A_H={len(A_H)}/135")

assert len(A_H) == 135
cert_json = cache / 'bank0_227p125_cert.json'
D_cert = dict(
    bank=0, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=135,
    gates=gates, coeff_L=coeff_L, hu_199=hu_211_c, hv_199=hv_211_c, coeff_H_199=coeff_H_211_c,
    H_199=H_211_c, U81_199=U_ext, U144_gates=G_ext,
    p1_199=p1_211, p2_199=p2_211, p3_199=p3_211,
    fix14_199=fix14_211, first_gates=first_gates, ord_full=ord_full, min_m0=33,
    p1_mask=513, p1_fix14_mask=513, n_tail_keep=N_TAIL, keep_p1=True,
    protect=[p1_1219], partial_controls=[], n_restore=2,
    stage3=stage3, stream=stream_ops, sparse=True,
)
cert_json.write_text(json.dumps(D_cert, separators=(",", ":")) + "\n")
log(f"SAVED FULL REPLAY CERT {cert_json}!! Now emitting KMB with peer_3084p125/bank0/emit.py...")
out_kmb = cache / 'angle_k_0.kmb'
subprocess.run([sys.executable, '-B', str(PEER_B0 / 'emit.py'), str(cert_json), str(out_kmb)], check=True)
log(f"EMITTED {out_kmb}!! SHA256={hashlib.sha256(out_kmb.read_bytes()).hexdigest()}")
