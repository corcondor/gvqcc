"""INSTANT DETERMINISTIC RECOVERY & FINISH OF HISTORIC inst=15 THEOREM 24 DOUBLE-SOLVE:
  - Fast-forwards rng=Random(240899) to inst=15 (exact match to task-8342's BANK 9 114-ORD SOLVED hit!)
  - Solves & saves 100%-verified Bank 9 114-ORD (ordinary9_joint_114.json, ZERO Bank 9 edits -> ZERO Bank 10..14 cascade!)
  - Solves & saves 100%-verified Bank 8 118-ORD (ordinary8_joint_118.json) from inst=15's rk8=71 using the PROVEN solve_b8_118_thm24.py pipeline!
  - Saves edits_b8_joint_118.json + spliced angles_b8_118_joint.npy!
"""
import os, sys, json, subprocess, time, itertools
from pathlib import Path
from random import Random
import numpy as np

os.environ.update(OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
ROOT = Path(r'C:\Users\81808\.openclaw\gvqcc\c3000')
SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch')
WORK = SCRATCH / 'thm24_b8_b9' / 'multi_thm24'
WORK.mkdir(parents=True, exist_ok=True)
BIN = SCRATCH / 'a54_bin'
CAP_EXE = str(ROOT / 'liveswitch' / 'cap.exe')

sys.path.insert(0, str(SCRATCH))
os.chdir(ROOT / 'a54')
sys.path.insert(1, str(ROOT / 'a54'))
sys.path.insert(2, str(ROOT / 'a48'))
sys.path.insert(3, str(ROOT / 'a10'))

import space, scan, drop, finish
import build as a10_build
from coupled_tmi_112 import *
from thm21_perturb.audit_thm21_all import get_thm20_row_moves
from thm24_b8_b9.solve_b8_118_thm24 import packs_38, recover_38, encode_relation, packet_73
from thm37_b12_117.solve_b12_117_chain import load_base_W, apply_edits_to_W

t0 = time.time()

# --- Exact Bank 8 setup (IDENTICAL to multi_thm24_b8_b9.py!) ---
dm8 = json.loads((ROOT / 'a49/ordinary8_3_1465836451305_2187_mixed.json').read_bytes())
R8, S8 = dm8['R'], dm8['S']; qm8 = 0x7ff; SB8 = basis(S8)
T8 = [tuple(g) for g in dm8['outer'][:42]]
Y8_full = CUT_DATA['8']['Y']
a8_0 = [[Y8_full[16 * r + c] for c in R8] for r in range(76)]
Z8 = [Y8_full[1216 + c] for c in range(3)]
pi8 = transpose(ortho(S8, 30), 30)

def vec8(table):
    z = []
    for r in range(1, 76):
        words = []
        for c in range(1, 13):
            v = table[r][c] ^ table[r][0] ^ table[0][c] ^ table[0][0]
            rem, b = reduce(SB8, v); assert not rem
            words.append(b)
        z.append(sum(outer(1 << j, t) for j, t in enumerate(words)))
    return z

Y8_0 = vec8(a8_0)
T8_tm = [(a, b, u, v, s & ~255) for a, b, u, v, s in T8]
W8_0 = xor_words(Y8_0, synth(T8_tm))
Ym8_0 = [compact(w, qm8) for w in block(W8_0, 8, 8)]

mvs8 = get_thm20_row_moves(8, 9, S8, R8, require_M_inv=False)
F8 = []
for r_idx, moves in enumerate(mvs8):
    if not moves: F8.append([]); continue
    full_img = [xorall(outer(4095 if j0 == 0 else (1 << (j0 - 1)), m0) for j0, m0 in mv.items()) for mv in moves]
    t_img = [x >> 192 for x in full_img]
    m_img = [(x >> 96) & ((1 << 96) - 1) for x in full_img]
    c_img = [contracted(x, qm8, 8) for x in m_img]
    K8 = ker([t_img[i] | (c_img[i] << 96) for i in range(len(moves))])
    B0 = {}; L0 = []
    for km in K8:
        p8 = compact(xorall(m_img[i] for i in bits(km)), qm8)
        if insert(B0, p8, 1 << len(L0))[0]:
            cm = {}
            for i in bits(km):
                for j0, m0 in moves[i].items():
                    c = R8[j0]; cm[c] = cm.get(c, 0) ^ combine(S8, m0)
            L0.append((p8, cm))
    F8.append(L0)

rich_rows8 = sorted([i for i in range(75) if F8[i]], key=lambda i: len(F8[i]), reverse=True)[:9]
Us8 = set(rich_rows8)
fixed8 = [Ym8_0[i] for i in range(75) if i not in Us8]
Pq8 = qspace(fixed8, 88); dq8 = 88 - rank(fixed8)
Rq8 = [combine(Pq8, x) for x in Ym8_0]
Qq8 = [[combine(Pq8, x[0]) for x in F8[i]] for i in range(75)]
cols8 = [(i, j) for i in rich_rows8 for j in range(len(F8[i]))]

# Fast-forward rng=Random(240899) to inst=15!
rng = Random(240899)
Ym8_cur = a8_cur = a9_sh = edits_b8 = None
R9, S9, q9, T9, M9, I9, qm9, zz9 = space.data(9)
SB9 = basis(S9)
Y9_orig = list(CUT_DATA['9']['Y'])
a9_orig = [[Y9_orig[16 * r + c] for c in R9] for r in range(76)]
Z9 = [Y9_orig[1216 + c] for c in range(3)]
pi9 = transpose(ortho(S9, 30), 30)

for inst in range(16):
    sol8 = None
    for _ in range(30):
        lam = [rng.randrange(1, 16) for _ in range(75)]
        if rank([lam[i] for i in rich_rows8]) < 4: continue
        rhs = xorall(outer(Rq8[i], lam[i], dq8) for i in rich_rows8)
        G = [outer(Qq8[i][j], lam[i], dq8) for i, j in cols8]
        sol8 = rsolve(G, rhs)
        if sol8 is not None: break
    assert sol8 is not None
    z_m = sol8[0] ^ combine(sol8[1], rng.getrandbits(len(sol8[1])))
    if inst == 15:
        Ym8_cur = list(Ym8_0); edits_b8 = {}
        for bi in bits(z_m):
            ii, jj = cols8[bi]
            p8, cm = F8[ii][jj]
            Ym8_cur[ii] ^= p8
            for c, v30 in cm.items():
                if not v30: continue
                ad = 16 * (ii + 1) + c; edits_b8[ad] = edits_b8.get(ad, 0) ^ v30
        edits_b8 = {a: v for a, v in edits_b8.items() if v}
        assert rank(Ym8_cur) <= 71
        a8_cur = [r.copy() for r in a8_0]
        a9_sh = [r.copy() for r in a9_orig]
        for ad, v30 in edits_b8.items():
            ri, cc = divmod(ad, 16)
            a8_cur[ri][R8.index(cc)] ^= v30
            if cc in R9: a9_sh[ri][R9.index(cc)] ^= v30
        print(f'[inst=15] Recovered! rk8={rank(Ym8_cur)} edits={len(edits_b8)} dt={time.time()-t0:.2f}s', flush=True)

def rows_S9(table):
    out_all = [0]; out_M = [0]
    for r in range(1, 76):
        w_all = 0; w_m = 0
        for c in range(1, 13):
            v = table[r][c] ^ table[r][0] ^ table[0][c] ^ table[0][0]
            rem, b = reduce(SB9, v); assert not rem
            for j in range(23):
                if (b >> j) & 1: w_all |= 1 << (12 * j + (c - 1))
            for j in range(8):
                if (b >> (8 + j)) & 1: w_m |= 1 << (12 * j + (c - 1))
        out_all.append(w_all); out_M.append(w_m)
    return out_all, out_M

def companion(a, z): return (z & ~a) if dot(a, z) else (z & a)

# === STEP 1: Recover & SAVE Bank 9 114-ORD certificate on top9_275769_101_2535 (ti=2, inst=15)! ===
sh_all9, sh_M9 = rows_S9(a9_sh)
tn = 'top9_275769_101_2535'
ti = 2
_, F9, Z9_i, qa9 = drop.load(tn)
pr_F9 = space.productrows(F9, 255, 8)
L_Z = [space.profiles([g[:4] + (1,)], qm9) for i, g in enumerate(F9) if i in Z9_i]
W_sh = [a ^ b for a, b in zip(sh_M9, pr_F9)]
P_sh = [space.compact(x, qm9) for x in W_sh[1:]]
rel_in = space.relinput(P_sh, L_Z)
dp = WORK / 'inst15_b9.dropped'
with dp.open('wb') as out:
    subprocess.run([str(BIN / 'six.exe'), str(88001 + 15 * 20 + ti), '250', '4000000'], input=rel_in, stdout=out, check=True)

qi_target = 0x9e7
h_q = sum(dot(space.decompress(1 << j, qm9), qi_target) << j for j in range(11))
pk = subprocess.run([str(BIN / 'pick.exe'), str(h_q), str(dp), '15', '1'], input=rel_in, stdout=subprocess.PIPE, check=True)
rows = [tuple(map(int, ln.split())) for ln in pk.stdout.decode().splitlines()]
rows = [r for r in rows if r[0] >= 524]
print(f'[B9 inst=15] pick(qi=0x9e7) found {len(rows)} rows >=524: {[r[0] for r in rows[:5]]}', flush=True)

def col9(i, r_row):
    x = i | (1 << 7) | (combine(pi9, r_row[0]) << 8)
    return x ^ ((r_row[0] ^ r_row[1]) << 15) ^ ((r_row[0] ^ r_row[2]) << 45)
pz9, Kz9 = rsolve([col9(i, r_row) for i, r_row in enumerate(a9_sh)], col9(76, Z9))
ch9 = [r_row[0] for r_row in a9_sh]

cert9 = None
for row in rows:
    G_c = scan.changed(F9, Z9_i, row[1])
    W_c = [a ^ b for a, b in zip(sh_M9, space.productrows(G_c, 255, 8))]
    P_c = [space.compact(x, qm9) for x in W_c[1:]]
    U72 = [x for x, _ in space.solve(P_c)[0].values()]
    if len(U72) != 72: continue
    U73 = U72 + [space.combine(space.units(U72), row[2])]
    tri_p = WORK / 'inst15_b9.tri'
    with tri_p.open('wb') as out:
        subprocess.run([str(BIN / 'quick.exe'), '18', '16'], input=space.packet(U73, str(row[1])), stdout=out, check=True)
    Q_e = space.quotient(U73, 88); aux_e = space.units(U73)
    raw = (' '.join(map(str, [h_q] + Q_e)) + '\n').encode()
    pf = subprocess.run([str(BIN / 'filter.exe'), str(tri_p)], input=raw, stdout=subprocess.PIPE, check=True)
    flines = pf.stdout.decode().splitlines()
    hits = [ln for ln in flines[:-1] if int(ln.split()[-1]) >= 38]
    print(f'  sc={row[0]} {flines[-1]} hits38={len(hits)}', flush=True)
    for ln in hits:
        parts = ln.split()
        x_v, y_v, z_v, t_v, a_v = map(int, parts[2:7])
        U76 = U73 + [space.combine(aux_e, v) for v in (x_v, y_v, z_v)]
        for pairs, B_pack in itertools.islice(finish.variants(U76, h_q, t_v, a_v, 38), 3000):
            mm = finish.lift(P_c, pairs, B_pack, qm9)
            A75 = G_c + mm
            C_con = [v >> 1 for v in space.contract(A75, qi_target)]
            B_con, K_con = space.solve(C_con)
            if len(B_con) < 74: continue
            W_i0 = [a ^ b for a, b in zip(sh_all9[1:], space.productrows(A75, (1 << 23) - 1)[1:])]
            cols_i = [sum(dot(b >> (12 * j), qi_target) << r_i for r_i, b in enumerate(W_i0)) for j in range(8)]
            sols_i = [space.reduce(B_con, x) for x in cols_i]
            if any(r_s for r_s, _ in sols_i): continue
            for k_rep in range(1 if not K_con else 12):
                coeff = [m_s ^ (space.combine(K_con, rng.randrange(1 << len(K_con))) if K_con else 0) for _, m_s in sols_i]
                F_lbl = transpose(coeff, 75)
                H75 = [(a, b, u, v, (s & ~255) | f_l) for (a, b, u, v, s), f_l in zip(A75, F_lbl)]
                P_I = [a ^ b for a, b in zip(sh_all9, space.productrows(H75, (1 << 23) - 1))]
                def val23(zm):
                    y = combine(ch9, zm) ^ Z9[0]
                    rem, u = reduce(SB9, y); assert not rem
                    return u ^ xorall(s for a, b, _, _, s in H75 if form(a, b, zm))
                tz = len(Kz9); iz0 = val23(pz9); cz0 = [val23(pz9 ^ v) ^ iz0 for v in Kz9]
                crz = [[val23(pz9 ^ v ^ u) ^ cz0[j] ^ cz0[i] ^ iz0 for i, u in enumerate(Kz9[:j])] for j, v in enumerate(Kz9)]
                rz = np.zeros(1 << tz, dtype=np.uint32); rz[0] = iz0
                for j in range(tz):
                    at = 1 << j; ra = np.zeros(at, dtype=np.uint32); ra[0] = cz0[j]
                    for ic, vc in enumerate(crz[j]): m0 = 1 << ic; ra[m0:2 * m0] = ra[:m0] ^ vc
                    rz[at:at * 2] = rz[:at] ^ ra
                zh = [(pz9 ^ combine(Kz9, int(idx)), int(rz[idx])) for idx in np.flatnonzero(rz < 256)]
                if not zh: continue
                for zm_w, L_in in a10_build.complete(P_I, qi_target, rng, zh, 80):
                    r_rem = next(y for t, y in zh if t == zm_w) ^ xorall(s for a, b, u, v, s in L_in if v and form(a, b, zm_w))
                    if r_rem:
                        al, bl, ul, vl, sl = L_in[-1]
                        assert sl == r_rem and vl == bl == 0
                        wc = companion(al, zm_w); bl = wc & -wc; assert form(al, bl, zm_w)
                        L_in[-1] = (al, bl, ul, vl, sl)
                    G114 = H75 + L_in; assert len(G114) == 114
                    g30_77 = [(a0 | (dot(a0, zm_w) << 76), b0 | (dot(b0, zm_w) << 76), u0, v0, combine(S9, s0)) for a0, b0, u0, v0, s0 in G114]
                    def val9(y, j):
                        return xorall(s30 for a0, b0, u0, v0, s30 in g30_77 if (((a0 >> y) ^ ((v0 << 1) >> j)) & ((b0 >> y) ^ ((u0 << 1) >> j))) & 1)
                    h30 = [a9_sh[y][0] ^ val9(y, 0) for y in range(76)] + [Z9[0] ^ val9(76, 0)]
                    l30 = [a9_sh[0][j] ^ val9(0, j) ^ h30[0] for j in range(13)]
                    assert combine(h30[:76], zm_w) == h30[76]
                    for r_chk in range(76):
                        for j_chk in range(13):
                            assert (h30[r_chk] ^ l30[j_chk] ^ val9(r_chk, j_chk)) == a9_sh[r_chk][j_chk]
                    for c_chk in range(3):
                        assert (h30[76] ^ l30[c_chk] ^ val9(76, c_chk)) == Z9[c_chk]
                    cert9 = dict(k=9, z=zm_w, ordinary=R9, high=h30, low=l30, gates=g30_77)
                    break
                if cert9 is not None: break
            if cert9 is not None: break
        if cert9 is not None: break
    if cert9 is not None: break

assert cert9 is not None, 'Failed to reproduce cert9!'
(WORK / 'ordinary9_joint_114.json').write_text(json.dumps(cert9))
(WORK / 'edits_b8_joint_118.json').write_text(json.dumps({str(k): int(v) for k, v in edits_b8.items()}))
W0 = load_base_W()
W8 = apply_edits_to_W(W0, 8, edits_b8)
np.save(WORK / 'angles_b8_118_joint.npy', W8.astype(np.uint8))
print(f'*** SAVED 100%-VERIFIED ordinary9_joint_114.json + edits_b8_joint_118.json + angles_b8_118_joint.npy (dt={time.time()-t0:.1f}s)!! ***', flush=True)

# === STEP 2: Solve Bank 8 = 118 ORD from inst=15's rk8=71 using PROVEN solve_b8_118_thm24.py logic!! ===
E8 = [x for x, _ in basis(Ym8_cur).values()]
Y8_cur = vec8(a8_cur)
def col8(i, r_row):
    x = i | (1 << 7) | (combine(pi8, r_row[0]) << 8)
    return x ^ ((r_row[0] ^ r_row[1]) << 14) ^ ((r_row[0] ^ r_row[2]) << 44)
p_z, K_z = rsolve([col8(i, r_row) for i, r_row in enumerate(a8_cur)], col8(76, Z8))
cur_h = [r_row[0] for r_row in a8_cur]
Q8 = qspace(E8, 88)
dirs_T8 = sorted(
    [(p, q) for q in range(1, 4096) if q != qm8 and (p := sum(bool((a if dot(u, q) else 0) ^ (b if dot(v, q) else 0)) for a, b, u, v, _ in T8)) >= 38],
    reverse=True,
)
print(f'[B8-118 inst=15] rk(E8)={len(E8)} z_dim={len(K_z)} dirs_T8={len(dirs_T8)} top5={[(p, hex(q)) for p, q in dirs_T8[:5]]}', flush=True)

rng8 = Random(811815)
for attempt in range(4):
    qi_pool = list(dirs_T8[:64])
    if attempt > 0: rng8.shuffle(qi_pool)
    for qi_idx, (act_T, qi) in enumerate(qi_pool):
        h11 = f11(qi, qm8)
        if not h11: continue
        m_in = f'{88 - len(E8)} {h11} ' + ' '.join(map(str, Q8)) + '\n'
        pr = subprocess.run([CAP_EXE, '96', '12', str(24800 + attempt * 1000 + qi_idx), '38', '2'], input=m_in, text=True, capture_output=True)
        c_lines = sorted([list(map(int, l.split())) for l in pr.stdout.splitlines() if l.strip()], reverse=True)
        if not c_lines or c_lines[0][0] < 38: continue
        print(f'  [B8 cap38] att={attempt} qi={hex(qi)} act_T={act_T} hits={len(c_lines)}(top={c_lines[0][0]}) dt={time.time()-t0:.1f}s', flush=True)
        for x_idx, (cnt, tot, *entries) in enumerate(c_lines[:10]):
            if cnt < 38: break
            X76 = extend_E(E8, entries)
            for pairs, bag in packs_38(X76, h11, act_T, limit=24):
                M8 = recover_38(Ym8_cur, pairs, bag, qm8, shift=8)
                A80 = T8_tm + M8
                C_con = [v >> 1 for v in contractxy(A80, qi)]
                B_con = basis(C_con)
                if len(B_con) < 75: continue
                K_con = ker(C_con)
                assert len(K_con) == 5
                W_res0 = xor_words(Y8_cur, synth(A80))
                cols_i = [sum(dot(b >> (12 * j), qi) << r_i for r_i, b in enumerate(W_res0)) for j in range(8)]
                sols_i = [reduce(B_con, x) for x in cols_i]
                if any(r_s for r_s, _ in sols_i): continue
                F_lbl = transpose([m_s for _, m_s in sols_i], 80)
                F80 = [(a, b, u, v, (s & ~255) | f_l) for (a, b, u, v, s), f_l in zip(A80, F_lbl)]
                def val24(zm):
                    y = combine(cur_h, zm) ^ Z8[0]
                    rem, u = reduce(SB8, y); assert not rem
                    return u ^ xorall(s for a, b, _, _, s in F80 if form(a, b, zm))
                t_z = len(K_z); init_z = val24(p_z); co_z = [val24(p_z ^ v) ^ init_z for v in K_z]
                cross_z = [[val24(p_z ^ v ^ u) ^ co_z[j] ^ co_z[i] ^ init_z for i, u in enumerate(K_z[:j])] for j, v in enumerate(K_z)]
                raw_z = np.zeros(1 << t_z, dtype=np.uint32); raw_z[0] = init_z
                for j in range(t_z):
                    at = 1 << j; ra = np.zeros(at, dtype=np.uint32); ra[0] = co_z[j]
                    for i_c, v_c in enumerate(cross_z[j]): m0 = 1 << i_c; ra[m0:2 * m0] = ra[:m0] ^ v_c
                    raw_z[at:at * 2] = raw_z[:at] ^ ra
                z_hits = [(p_z ^ combine(K_z, int(idx)), int(raw_z[idx])) for idx in np.flatnonzero(raw_z < 256)]
                if not z_hits: continue
                K_ord = sorted(K_con, key=lambda m: (m.bit_count(), m.bit_count() == 1 and not F80[m.bit_length() - 1][3]))
                U_in = xor_words(Y8_cur, synth(F80))
                P_in = [compact(w, qi) for w in U_in]
                L_in = []
                for km in K_ord:
                    Y_k = synth([(a, b, u, v, (km >> idx_g) & 1) for idx_g, (a, b, u, v, _) in enumerate(F80)])
                    L_in.append([compact(y, qi) for y in Y_k])
                rel_in8 = encode_relation(P_in, L_in)
                if rel_in8 is None: continue
                pr_rel = subprocess.run([str(BIN / 'relation.exe'), '65536'], input=rel_in8, capture_output=True)
                entries_r = []
                for line in pr_rel.stdout.decode('ascii', errors='ignore').splitlines():
                    if not line.startswith('MATCH '): continue
                    toks = line.split()
                    n_r = int(toks[1])
                    if int(toks[2]) != 73: continue
                    ca_r, od_r = int(toks[-2]), int(toks[-1])
                    entries_r.append((6 * ca_r + od_r, ca_r, od_r, n_r))
                entries_r.sort(reverse=True)
                print(f'    [B8 REL HIT!] qi={hex(qi)} z_hits={len(z_hits)} rel73={len(entries_r)} top={entries_r[0] if entries_r else None} dt={time.time()-t0:.1f}s', flush=True)
                for sc_r, ca_r, od_r, n_r in entries_r[:16]:
                    masks_r = [(n_r >> (8 * ii)) & 255 for ii in range(5)]
                    G_sh = [(a, b, u, v, s ^ combine(masks_r, w)) for (a, b, u, v, s), w in zip(F80, transpose(K_ord, 80))]
                    W_in = list(P_in)
                    for jj in bits(n_r):
                        W_in = [w ^ (x << (11 * (jj % 8))) for w, x in zip(W_in, L_in[jj // 8])]
                    B_u = basis(W_in)
                    U73 = [v for v, _ in B_u.values()]
                    assert len(U73) == 73
                    pr_q = subprocess.run([str(BIN / 'quick.exe'), '20', '18'], input=packet_73(U73, str(n_r)), capture_output=True)
                    aux = [1 << j for j in range(88) if j not in B_u]
                    q_hits = []; seen_q = set()
                    for ln in pr_q.stdout.decode('ascii', errors='ignore').splitlines():
                        if not ln.startswith('HIT '): continue
                        _, a_q, b_q, c_q, t_q = map(int, ln.split()[1:])
                        X_q = (a_q, b_q, c_q)
                        key_q = tuple(sorted(combine(X_q, ii) for ii in range(1, 8)))
                        if key_q not in seen_q:
                            seen_q.add(key_q); q_hits.append((t_q, X_q))
                    q_hits.sort(reverse=True)
                    if not q_hits: continue
                    z_vals = []
                    for zm, y0 in z_hits:
                        y_n = y0 ^ xorall((s ^ s0) for (_, _, _, _, s0), (a, b, _, _, s) in zip(F80, G_sh) if form(a, b, zm))
                        assert y_n < 256
                        z_vals.append((zm, y_n))
                    for t_q, X_q in q_hits[:12]:
                        E76 = U73 + [combine(aux, xv) for xv in X_q]
                        for sol_i, bag_i in packs_38(E76, 0, 0, limit=1500):
                            C38 = recover_38(W_in, sol_i, bag_i, qi, shift=0)
                            for zm, y_n in z_vals:
                                if y_n ^ xorall(s for a, b, u, v, s in C38 if form(a, b, zm)): continue
                                G118 = G_sh + C38; assert len(G118) == 118
                                gates_30_77 = [(a0 | (dot(a0, zm) << 76), b0 | (dot(b0, zm) << 76), u0, v0, combine(S8, s0)) for a0, b0, u0, v0, s0 in G118]
                                def val8(y, j):
                                    return xorall(s30 for a0, b0, u0, v0, s30 in gates_30_77 if (((a0 >> y) ^ ((v0 << 1) >> j)) & ((b0 >> y) ^ ((u0 << 1) >> j))) & 1)
                                high_30 = [a8_cur[y][0] ^ val8(y, 0) for y in range(76)] + [Z8[0] ^ val8(76, 0)]
                                low_30 = [a8_cur[0][j] ^ val8(0, j) ^ high_30[0] for j in range(13)]
                                assert combine(high_30[:76], zm) == high_30[76]
                                for r_chk in range(76):
                                    for j_chk in range(13):
                                        assert (high_30[r_chk] ^ low_30[j_chk] ^ val8(r_chk, j_chk)) == a8_cur[r_chk][j_chk]
                                for c_chk in range(3):
                                    assert (high_30[76] ^ low_30[c_chk] ^ val8(76, c_chk)) == Z8[c_chk]
                                cert8 = dict(k=8, z=zm, ordinary=R8, high=high_30, low=low_30, gates=gates_30_77)
                                (WORK / 'ordinary8_joint_118.json').write_text(json.dumps(cert8))
                                print(f'\n========== *** HISTORIC THEOREM 24 DOUBLE SOLVE 100% VERIFIED IN {time.time()-t0:.1f}s!! *** ==========', flush=True)
                                print(f'  Bank 8 = 118 ORD (was 119! -1 PAID at 80H -> 198, -2 PAID at 79H -> 197!!)', flush=True)
                                print(f'  Bank 9 = 114 ORD (ZERO Bank 9 edits -> ZERO Bank 10..14 cascade!!)', flush=True)
                                print(f'  Saved: {WORK}\\ordinary8_joint_118.json, ordinary9_joint_114.json, angles_b8_118_joint.npy', flush=True)
                                sys.exit(0)
raise RuntimeError('B8 solve exhausted!')
