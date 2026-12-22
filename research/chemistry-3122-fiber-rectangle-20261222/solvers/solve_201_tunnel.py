import sys, zipfile, subprocess, time, random, pickle, math
from collections import Counter
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\research\gdrive_14Ihjh\extracted\ANGLE\Research\Endpoint')
from inner import *
from solve_201_fast import Program, Emit, find_min_covers, new_duals

C76 = (1 << 76) - 1; M64 = (1 << 64) - 1
SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch')
BILIN0 = str(SCRATCH / 'bilin_no0_omp.exe')
GUIDED = str(SCRATCH / 'guided_bilin_omp.exe')
SOLVE_ALL = str(SCRATCH / 'solve_rows_all_omp.exe')
zf = zipfile.ZipFile(r'C:\Users\81808\.openclaw\gvqcc\research\gvqcc-20261216\Chemistry_3166_verified_dfthcsos.zip')
prefix = [n for n in zf.namelist() if n.endswith('submission.npz')][0][:-len('submission.npz')]

def span_key(U):
    B = bs(U)
    keys = sorted(B.keys())
    vecs = [B[k][0] for k in keys]
    for i in range(len(vecs)):
        for j in range(i):
            if (vecs[j] >> keys[i]) & 1: vecs[j] ^= vecs[i]
    return tuple(vecs)

def run_bilin0(vecs, H_P, H_Q, max_sols=4, mode=0, seed=1):
    d = len(vecs); M = len(H_P)
    piP = [sum(((r >> y) & 1) << ri for ri, r in enumerate(H_P)) for y in range(77)]
    piQ = [sum(((r >> y) & 1) << ri for ri, r in enumerate(H_Q)) for y in range(77)]
    lines = [f"{d} {M} {max_sols} {mode} {seed:x}"]
    Pm = [[0]*d for _ in range(d)]; Qm = [[0]*d for _ in range(d)]
    for i in range(1, d):
        vi = vecs[i]
        for j in range(i + 1, d):
            p = vi & vecs[j]
            Pm[i][j] = Pm[j][i] = apply(piP, p)
            Qm[i][j] = Qm[j][i] = apply(piQ, p)
    for i in range(d): lines.append(" ".join(f"{x:x}" for x in Pm[i]))
    for i in range(d): lines.append(" ".join(f"{x:x}" for x in Qm[i]))
    out = subprocess.run([BILIN0], input=("\n".join(lines) + "\n").encode(), capture_output=True, check=True).stdout.decode()
    return [(int(a, 16), int(b, 16)) for a, b in (ln.split() for ln in out.splitlines())]

def solve_bank_tunnel(k):
    t_start = time.time()
    G1, M1, S1, R1 = data(k)
    nh = len(G1) - 17
    low1, ph1, m1_1, m23_1, sels = [], [], [], [], {}
    for i in range(nh):
        v = G1[17+i]; cols = [rx(v, x)&C76 for x in range(16)]
        if all(c in (0, C76) for c in cols): low1.append(i)
        else:
            nz = [x for x in range(16) if cols[x] != 0]
            diffs = [x for x in range(16) if cols[x] != cols[0]]
            if len(nz) == 1: sels.setdefault(nz[0], []).append(i)
            elif len(diffs) == 0: ph1.append(i)
            elif len(diffs) == 1: m1_1.append((i, diffs[0]))
            else: m23_1.append(i)
    cb = m1_1[0][1]; m1_wis = [i for i,_ in m1_1]; pb1 = sels[cb]
    zn1 = [i for i in range(nh, len(M1)) if (rx(M1[i][3], 0)&C76)==0]
    mix1 = [i for i in range(nh, len(M1)) if i not in zn1]
    S_out = [v[0] for v in bs([S1[ti] for ti in mix1]).values()]
    Q6 = orth([v[0] for v in bs(S_out).values()], 30)
    q6_v0 = [rx(apply(G1, XX(R1[j] & ((1<<(17+nh))-1) for j in ids(qv))), 0) for qv in Q6]

    dvs = [(rx(G1[17+wi], cb) ^ rx(G1[17+wi], 0)) & C76 for wi in m1_wis]
    pats = [sum(((dvs[j]>>y)&1)<<j for j in range(len(m1_wis))) for y in range(76)]
    top_pat, _ = Counter(pats).most_common(1)[0]
    clean_m1 = sum(1<<y for y,p in enumerate(pats) if p == top_pat)
    pb_consts = [1 if (rx(G1[17+wi], cb) & clean_m1).bit_count() > clean_m1.bit_count()//2 else 0 for wi in pb1]
    G_z = G1[:]
    for j, wi in enumerate(m1_wis):
        want = C76 if ((top_pat>>j)&1) else 0
        G_z[17+wi] ^= XX(1<<(16*y+cb) for y in ids(dvs[j] ^ want))
    for wi, cbit in zip(pb1, pb_consts): G_z[17+wi] = mx[cb] if cbit else 0
    for wi in sorted(m23_1): G_z[17+wi] = apply(G_z, M1[wi][4]) & apply(G_z, M1[wi][5])

    t2 = NativeKMB.parse(zf.read(prefix + f'angle_k_{k}.kmb'))
    _, tr2, *_ = simulate(k, t=t2)
    init = getwords(k-1); B0 = [F] + addr + [init[i*7+5]^init[i*7+6] for i in range(5)]
    nh2 = sum(1 for r in tr2 if r[1][2] >= 46)
    G2 = B0 + [r[4] for r in tr2[:nh2]]
    A2 = bs(G2 + [r[4] for r in tr2[nh2:]])
    S2 = mat([red(A2, v)[1] for v in delta(k)], 17 + len(tr2))[17:]
    zn2 = [i for i in range(nh2, len(tr2)) if (rx(tr2[i][4], 0)&C76)==0]
    s_zn2 = [S2[zi] for zi in zn2]; Bzn2 = bs(s_zn2)
    D_tgt = delta(k)[:]; D = D_tgt[:]
    for ti in mix1:
        p = apply(G_z, M1[ti][4]) & apply(G_z, M1[ti][5])
        for j in ids(S1[ti]): D[j] ^= p
    for j in range(30): D[j] ^= apply(G_z, R1[j] & ((1<<(17+nh))-1))
    res_y = [sum(((rx(D[j], cb)>>y)&1)<<j for j in range(30)) for y in range(76)]
    bad_m = sum(1<<y for y,v in enumerate(res_y) if red(Bzn2, v)[0] != 0)

    B2 = bs(s_zn2); rem22 = []
    for s in S_out:
        if red(B2, s)[0] != 0: add(B2, s); rem22.append(s)
    D28 = orth(s_zn2, 30); Bd = {}; dual22 = []
    for d in D28:
        img22 = sum(((d&r).bit_count()&1)<<ri for ri,r in enumerate(rem22))
        if red(Bd, img22)[0] != 0: add(Bd, img22); dual22.append(d)
    def proj22(v30): return sum((((v30&d).bit_count()&1)<<bi) for bi,d in enumerate(dual22))

    pool = sorted(ph1 + m1_wis)
    Vpre = [rx(G1[j], 0) for j in range(17)] + [rx(G1[17+i], 0) for i in pool]
    B_pre = [x[0] for x in bs(Vpre).values()]
    B_pre_dict = bs(B_pre); H_pre = orth(B_pre, 77)
    pi_pre = [sum(((r>>y)&1)<<ri for ri,r in enumerate(H_pre)) for y in range(77)]

    B_base_orig = [x[0] for x in bs([rx(G1[j], 0) for j in range(17)]).values()]
    U20_orig = B_base_orig + [rx(G1[17+w], 0) for w in ph1[:12]]
    B_full20 = bs(U20_orig + q6_v0); V26 = []
    for v in B_pre:
        if red(B_full20, v)[0] != 0:
            add(B_full20, v, 1 << (26 + len(V26))); V26.append(v)
    assert len(V26) == 26
    def c26(v):
        r, c = red(B_full20, v); assert r == 0; return c >> 26

    F0 = rx(F, 0)
    Bf = bs([F0]); U20 = [F0]
    for v in U20_orig:
        if red(Bf, v)[0] != 0: add(Bf, v); U20.append(v)

    B77 = {k_: (v0, m) for k_, (v0, m) in B_full20.items()}
    for y in range(77):
        if red(B77, 1 << y)[0] != 0: add(B77, 1 << y, 0)
    piC = [red(B77, 1 << y)[1] >> 26 for y in range(77)]

    def run_guided_step(U_cur, X_cur, S_ys, max_out=256, mode=0, seed=1):
        d = len(U_cur); HQ = new_duals(U_cur, B_pre)
        piQ = [sum(((r >> y) & 1) << ri for ri, r in enumerate(HQ)) for y in range(77)]
        lines = [f"{d} 25 {len(S_ys)} {max_out} {mode} {seed:x}"]
        Pm = [[0]*d for _ in range(d)]; Qm = [[0]*d for _ in range(d)]; Cm = [[0]*d for _ in range(d)]
        for i in range(1, d):
            ui = U_cur[i]
            for j in range(i + 1, d):
                p = ui & U_cur[j]
                Pm[i][j] = Pm[j][i] = apply(pi_pre, p)
                Qm[i][j] = Qm[j][i] = apply(piQ, p)
                Cm[i][j] = Cm[j][i] = apply(piC, p)
        for i in range(d): lines.append(" ".join(f"{x:x}" for x in Pm[i]))
        for i in range(d): lines.append(" ".join(f"{x:x}" for x in Qm[i]))
        for i in range(d): lines.append(" ".join(f"{x:x}" for x in Cm[i]))
        for y in S_ys:
            xs = X_cur[y]
            lines.append(f"{len(xs)} " + " ".join(f"{x:x}" for x in xs))
        res = subprocess.run([GUIDED], input=("\n".join(lines) + "\n").encode(), capture_output=True, check=True)
        out_hits = []
        for ln in res.stdout.decode().splitlines():
            sc_s, a_s, b_s, cp_s = ln.split()
            out_hits.append((float(sc_s), int(a_s, 16), int(b_s, 16), int(cp_s, 16)))
        return out_hits, res.stderr.decode().strip()

    cache_p = SCRATCH / f'X26_bank{k}.pkl'
    X_all = pickle.loads(cache_p.read_bytes()) if cache_p.is_file() else {}
    need_ys = sorted(set(range(76)) - set(X_all.keys()))
    if need_ys:
        print(f"Solving {len(need_ys)} rows for Bank {k}...", flush=True)
        V_G1_wires = list(range(17)) + [17 + w for w in pool]
        fms = [0] * 26
        for w in V_G1_wires:
            rem, coef = red(B_full20, rx(G1[w], 0)); assert rem == 0
            for f in range(26):
                if (coef >> (26 + f)) & 1: fms[f] |= (1 << w)
        L24 = [proj22(sum((((R1[j]>>w)&1)<<j) for j in range(30))) for w in range(128)]
        lines = [f"26 {len(m23_1)} {len(mix1)} {len(need_ys)}"]
        for wi in sorted(m23_1):
            u, v = M1[wi][4], M1[wi][5]
            lines.append(f"{17+wi} {u&M64:x} {u>>64:x} {v&M64:x} {v>>64:x}")
        for ti in mix1:
            u, v = M1[ti][4], M1[ti][5]
            lines.append(f"{u&M64:x} {u>>64:x} {v&M64:x} {v>>64:x} {proj22(S1[ti]):x}")
        lines.append(" ".join(f"{x:x}" for x in L24))
        for m in fms: lines.append(f"{m&M64:x} {m>>64:x}")
        for y in need_ys:
            st = sum((((rx(G_z[w], cb)>>y)&1)<<w) for w in range(17+nh))
            d30 = sum((((rx(D_tgt[j], cb)>>y)&1)<<j) for j in range(30))
            lines.append(f"{y} {st&M64:x} {st>>64:x} {proj22(d30):x}")
        out = subprocess.run([SOLVE_ALL], input=("\n".join(lines)+"\n").encode(), capture_output=True, check=True).stdout.decode()
        for ln in out.splitlines():
            ps_s = ln.split(); y = int(ps_s[0])
            X_all[y] = [int(h, 16) for h in ps_s[2:] if int(h, 16) != 0]
        cache_p.write_bytes(pickle.dumps(X_all))
        print(f"Cached all {len(X_all)}/76 rows!", flush=True)

    covers = find_min_covers(B_pre, bad_m, trials=40000, max_w=32, seed=42+k)
    S_cands = []
    for v76, w in covers:
        if red(B_pre_dict, v76)[0] == 0: S_cands.append((v76, w))
        elif red(B_pre_dict, v76 | (1<<76))[0] == 0: S_cands.append((v76 | (1<<76), w))
    print(f"Bank {k}: {len(S_cands)} S_cands (min_w={S_cands[0][1]}), wts={[w for _,w in S_cands[:10]]}", flush=True)

    def find_b0_in_UQ(U_cur, sv, X_cur, S_ys):
        UQ = U_cur + q6_v0
        B_uqs = bs(UQ + [sv])
        Bs = {}; b_nulls = []
        for idx, u in enumerate(UQ):
            r, m = red(Bs, apply(pi_pre, sv & u), 1 << idx, add=True)
            if r == 0: b_nulls.append(m)
        res = []
        seen_cps = set()
        for cm in range(1, 1 << len(b_nulls)):
            b0 = apply(UQ, XX(b_nulls[j] for j in ids(cm)))
            ps = sv & b0
            if red(B_uqs, ps)[0] != 0:
                cps = c26(ps)
                if cps in seen_cps: continue
                seen_cps.add(cps)
                Xp = {y: [x for x in X_cur[y] if ((cps & x).bit_count() & 1) == 1] for y in S_ys}
                if all(Xp[y] for y in S_ys):
                    scp = sum(math.log(len(Xp[y])) for y in S_ys)
                    res.append((scp, b0, ps, Xp))
        res.sort(key=lambda t: -t[0])
        return res

    def try_extend_to_T7(U_start, g_start, sv):
        T7 = q6_v0 + [sv]
        U = list(U_start); gates = list(g_start)
        while True:
            rem = [v for v in T7 if red(bs(U), v)[0] != 0]
            if not rem: return U, gates
            H_P = orth(U + T7, 77); H_Q = new_duals(U, T7)
            sols = run_bilin0(U, H_P, H_Q, max_sols=2, mode=0 if len(U) <= 25 else 128, seed=len(U)*31+k)
            if not sols: return None, None
            a, b = sols[0]; p = apply(U, a) & apply(U, b)
            U.append(p); gates.append((a, b, p))

    def try_emit(U_ext, gates_ext, X_fin, sv, sw, b0, ps, S_ys):
        chosen_x = {y: X_fin[y][0] for y in S_ys}
        nS = len(S_ys)
        Lb_basis = [0] * 26 + [sum((((chosen_x[y] >> f) & 1) << yi) for yi, y in enumerate(S_ys)) for f in range(26)]
        def eval_Lb(v77):
            _, coef = red(B_full20, v77)
            return apply(Lb_basis, coef)
        for u in U_ext: assert eval_Lb(u) == 0
        assert eval_Lb(ps) == (1 << nS) - 1
        W = [(u, 0) for u in U_ext] + [(ps, (1 << nS) - 1)]
        m1_gates = []
        while len(W) < 52:
            d_cur = len(W)
            W0 = [v0 for v0, _ in W]
            H_Q = new_duals(W0, B_pre)
            piQ = [sum(((r >> y) & 1) << ri for ri, r in enumerate(H_Q)) for y in range(77)]
            M_tot = 25 + nS
            w_s0 = [sum((((v0 >> y) & 1) << yi) for yi, y in enumerate(S_ys)) for v0, _ in W]
            w_scb = [w_s0[i] ^ W[i][1] for i in range(d_cur)]
            glines = [f"{d_cur} {M_tot} 4 {2048 if d_cur <= 33 else 64} {3000 + d_cur * 17 + k:x}"]
            P_mat = [[0] * d_cur for _ in range(d_cur)]; Q_mat = [[0] * d_cur for _ in range(d_cur)]
            for i in range(1, d_cur):
                for j in range(i + 1, d_cur):
                    p0 = W[i][0] & W[j][0]
                    p_pre = apply(pi_pre, p0)
                    dv_actual = (w_scb[i] & w_scb[j]) ^ (w_s0[i] & w_s0[j])
                    dv_want = eval_Lb(p0)
                    P_mat[i][j] = P_mat[j][i] = p_pre | ((dv_actual ^ dv_want) << 25)
                    Q_mat[i][j] = Q_mat[j][i] = apply(piQ, p0)
            for i in range(d_cur): glines.append(" ".join(f"{x:x}" for x in P_mat[i]))
            for i in range(d_cur): glines.append(" ".join(f"{x:x}" for x in Q_mat[i]))
            gout = subprocess.run([BILIN0], input=("\n".join(glines) + "\n").encode(), capture_output=True, check=True).stdout.decode()
            gsols = [(int(a, 16), int(b, 16)) for a, b in (ln.split() for ln in gout.splitlines())]
            if not gsols:
                print(f"    graph(L_b) missed at d={d_cur}", flush=True); return None
            a, b = gsols[0]
            p0 = apply(W0, a) & apply(W0, b)
            dv = (apply(w_scb, a) & apply(w_scb, b)) ^ (apply(w_s0, a) & apply(w_s0, b))
            assert apply(pi_pre, p0) == 0 and dv == eval_Lb(p0)
            W.append((p0, dv)); m1_gates.append((a, b, p0, dv))

        pg = Program(k, B0)
        for wi in low1: _, a, b, _, _, _ = M1[wi]; pg.mul(a, b, f'low_{wi}')
        for wi in ph1[:12]: _, a, b, _, _, _ = M1[wi]; pg.mul(a, b, f'ph_{wi}')
        U_1219 = [high(u) for u in U20]
        for gi, (am, bm, p0) in enumerate(gates_ext):
            af = apply(U_1219, am); bf = apply(U_1219, bm)
            pg.mul(af, bf, f'uext_{gi}'); U_1219.append(af & bf)
        af_s = high(sv); bf_s = high(b0) ^ mx[cb]
        pg.mul(af_s, bf_s, 'm1_seed')
        W_1219 = U_1219 + [af_s & bf_s]
        for gi, (am, bm, p0, dv) in enumerate(m1_gates):
            af = apply(W_1219, am); bf = apply(W_1219, bm)
            pg.mul(af, bf, f'm1_{gi}'); W_1219.append(af & bf)
        BW_0 = bs([rx(v, 0) for v in W_1219])
        g1_to_new = {j: B0[j] for j in range(17)}
        for wi in low1: g1_to_new[17 + wi] = G1[17 + wi]
        m1_idx_map = {wi: idx for idx, wi in enumerate(m1_wis)}
        for wi in ph1 + m1_wis:
            c0 = rx(G1[17 + wi], 0)
            rem, cm = red(BW_0, c0); assert rem == 0
            v_new = apply(W_1219, cm)
            if wi in m1_idx_map and ((top_pat >> m1_idx_map[wi]) & 1): v_new ^= mx[cb]
            g1_to_new[17 + wi] = v_new
        for wi, cbit in zip(pb1, pb_consts): g1_to_new[17 + wi] = mx[cb] if cbit else 0
        rest_head = sorted([i for i in range(nh) if i not in low1 and i not in ph1 and i not in m1_wis and i not in pb1])
        for wi in rest_head:
            _, _, _, _, u, v = M1[wi]
            af = XX(g1_to_new[j] for j in ids(u)); bf = XX(g1_to_new[j] for j in ids(v))
            pg.mul(af, bf, f'rest_{wi}'); g1_to_new[17 + wi] = af & bf
        for ti in mix1:
            _, _, _, _, u, v = M1[ti]
            af = XX(g1_to_new[j] for j in ids(u)); bf = XX(g1_to_new[j] for j in ids(v))
            pg.pay(af, bf, S1[ti], f'mix_{ti}')
        cut_cb = F ^ mx[cb]
        B_nocb = bs([v & cut_cb for v in pg.ix])
        L_nocb = [apply(pg.ix, express(B_nocb, pg.delta[j] & cut_cb)) for j in range(30)]
        rem_cb = [rx(pg.delta[j] ^ L_nocb[j], cb) & C76 for j in range(30)]
        z_masks = [0, 0]
        for y in range(76):
            v30 = sum(((rem_cb[j] >> y) & 1) << j for j in range(30))
            r, cm = red(Bzn2, v30); assert r == 0
            if cm & 1: z_masks[0] |= (1 << y)
            if cm & 2: z_masks[1] |= (1 << y)
        A_cb = bs([v & mx[cb] for v in pg.ix])
        for zi in range(2):
            u = express(A_cb, mixmask(cb, z_masks[zi]))
            pg.pay(mx[cb], apply(pg.ix, u), s_zn2[zi], f'zn_{zi}')
        pg.finish()
        t_out = Emit().compile(pg)
        paid = len(pg.head) + len(pg.tail)
        old, new = getwords(k - 1), getwords(k)
        for x, y in [(old, new), (new, old)]:
            out_w, tr_w, ph_w, *_ = simulate(k, x, t=t_out)
            assert out_w == addr + y + [0] * 82
            assert not any(ph_w)
        out_path = SCRATCH / f'angle_k_{k}_paid{paid}.kmb'
        out_path.write_bytes(t_out.to_bytes())
        print(f"\n============================================================", flush=True)
        print(f"*** BREAKTHROUGH!! Bank {k}: paid={paid} (was 202, -1!), width={t_out.header[1]}Q, exact fwd+rev PASS in {time.time()-t_start:.2f}s -> {out_path} ***", flush=True)
        print(f"============================================================\n", flush=True)
        return out_path

    # Main Q6-Tunnel search on min_w S_cands!
    for si, (sv, sw) in enumerate(S_cands[:8]):
        S_ys = list(ids(sv & C76))
        c_sv = c26(sv)
        X0 = {y: [x for x in X_all[y] if ((c_sv & x).bit_count() & 1) == 0] for y in S_ys}
        if not all(X0[y] for y in S_ys): continue
        print(f"\n=== S_cand[{si}] |S|={sw}: avg0={sum(len(X0[y]) for y in S_ys)/sw:.2f} ===", flush=True)

        # Step 1 (d=20->21) WITHOUT p_s yet!
        t1 = time.time()
        h1, st1 = run_guided_step(U20, X0, S_ys, max_out=512, mode=0, seed=1)
        beam1 = []; seen = set()
        for sc, a, b, cp in h1:
            p = apply(U20, a) & apply(U20, b)
            U1 = U20 + [p]; sk = span_key(U1)
            if sk in seen: continue
            seen.add(sk)
            X1 = {y: [x for x in X0[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
            beam1.append((sc, U1, [(a, b, p)], X1))
        print(f"  Step 1 (d=20->21, {time.time()-t1:.2f}s): unique={len(beam1)}, best avg={sum(len(beam1[0][3][y]) for y in S_ys)/sw:.2f}", flush=True)

        # Step 2 (d=21->22): expand top 100 U21 -> ~3000 unique U22!
        t2s = time.time()
        beam2 = []; seen = set()
        for sc1, U1, g1, X1 in beam1[:100]:
            h2, _ = run_guided_step(U1, X1, S_ys, max_out=64, mode=0, seed=2)
            for sc, a, b, cp in h2:
                p = apply(U1, a) & apply(U1, b)
                U2 = U1 + [p]; sk = span_key(U2)
                if sk in seen: continue
                seen.add(sk)
                X2 = {y: [x for x in X1[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                beam2.append((sc, U2, g1 + [(a, b, p)], X2))
        beam2.sort(key=lambda t: -t[0])
        print(f"  Step 2 (d=21->22, {time.time()-t2s:.2f}s): unique={len(beam2)}, best sc={beam2[0][0]:.2f}, avg={sum(len(beam2[0][3][y]) for y in S_ys)/sw:.2f}", flush=True)

        # Q6-TUNNEL (d=22->23, M=48, prob=1/384): check ALL beam2[:2500] for hit in T7 = Q6 + [sv]!
        T7 = q6_v0 + [sv]
        tt = time.time()
        tun_hits = 0
        for idx2, (sc2, U2, g2, X2) in enumerate(beam2[:2500]):
            H_P = orth(U2 + T7, 77); H_Q = new_duals(U2, T7)
            sols = run_bilin0(U2, H_P, H_Q, max_sols=2, mode=0, seed=idx2+1)
            if not sols: continue
            tun_hits += 1
            a, b = sols[0]; q1 = apply(U2, a) & apply(U2, b)
            U23s = U2 + [q1]; g23s = g2 + [(a, b, q1)]
            print(f"  *** Q6-TUNNEL HIT #{tun_hits} at idx2={idx2} ({time.time()-tt:.2f}s)! sc2={sc2:.2f}, avg={sum(len(X2[y]) for y in S_ys)/sw:.2f} ***", flush=True)

            # Option A: Pick b0 in U23s + Q6 FIRST, then Step 3 (d=23->24) -> extend to U30!
            b0_cands = find_b0_in_UQ(U23s, sv, X2, S_ys)
            print(f"    b0 in U23*+Q6: {len(b0_cands)} surviving" + (f" (best sc={b0_cands[0][0]:.2f}, avg={sum(len(b0_cands[0][3][y]) for y in S_ys)/sw:.2f})" if b0_cands else ""), flush=True)
            for bi, (scp, b0, ps, X2p) in enumerate(b0_cands[:4]):
                h3, st3 = run_guided_step(U23s, X2p, S_ys, max_out=256, mode=0, seed=3)
                print(f"      b0[{bi}] Step 3 (d=23->24): {st3}, got {len(h3)}", flush=True)
                seen4 = set()
                for sc3, a3, b3, cp3 in h3:
                    p3 = apply(U23s, a3) & apply(U23s, b3)
                    U24s = U23s + [p3]; sk = span_key(U24s)
                    if sk in seen4: continue
                    seen4.add(sk)
                    U30, g30 = try_extend_to_T7(U24s, g23s + [(a3, b3, p3)], sv)
                    if U30 is not None:
                        X3p = {y: [x for x in X2p[y] if ((cp3 & x).bit_count() & 1) == 0] for y in S_ys}
                        print(f"      *** U24* -> U30 JACKPOT!! Emitting 201-paid KMB... ***", flush=True)
                        res = try_emit(U30, g30, X3p, sv, sw, b0, ps, S_ys)
                        if res is not None: return res

            # Option B: Step 3 (d=23->24) WITHOUT p_s yet, THEN pick b0 in U24*+Q6 -> extend to U30!
            h3b, st3b = run_guided_step(U23s, X2, S_ys, max_out=512, mode=0, seed=4)
            print(f"    Option B Step 3 (no p_s): {st3b}, got {len(h3b)}", flush=True)
            seen4b = set()
            for sc3, a3, b3, cp3 in h3b:
                p3 = apply(U23s, a3) & apply(U23s, b3)
                U24s = U23s + [p3]; sk = span_key(U24s)
                if sk in seen4b: continue
                seen4b.add(sk)
                X3 = {y: [x for x in X2[y] if ((cp3 & x).bit_count() & 1) == 0] for y in S_ys}
                b0s4 = find_b0_in_UQ(U24s, sv, X3, S_ys)
                if not b0s4: continue
                U30, g30 = try_extend_to_T7(U24s, g23s + [(a3, b3, p3)], sv)
                if U30 is not None:
                    scp, b0, ps, X3p = b0s4[0]
                    print(f"    *** Option B U24* -> U30 JACKPOT!! Emitting 201-paid KMB... ***", flush=True)
                    res = try_emit(U30, g30, X3p, sv, sw, b0, ps, S_ys)
                    if res is not None: return res
        print(f"  Q6-Tunnel done on {min(len(beam2),2500)} U22s in {time.time()-tt:.2f}s: {tun_hits} hits", flush=True)
    print(f"Bank {k}: finished without hit.")
    return None

if __name__ == '__main__':
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    solve_bank_tunnel(k)
