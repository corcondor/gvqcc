import sys, zipfile, subprocess, time, random, pickle, math
from collections import Counter
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\research\gdrive_14Ihjh\extracted\ANGLE\Research\Endpoint')
from inner import *
from solve_201_fast import Program, Emit, find_min_covers, new_duals, high, express, mixmask
from solve_201_tunnel import span_key, run_bilin0
from solve_201_u21tunnel import run_tunnel_batch, true_sc

C76 = (1 << 76) - 1; M64 = (1 << 64) - 1
SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch')
BILIN0 = str(SCRATCH / 'bilin_no0_omp.exe')
GUIDED = str(SCRATCH / 'guided_bilin_omp.exe')
GUIDED_BATCH = str(SCRATCH / 'guided_batch_omp.exe')
SOLVE_ALL = str(SCRATCH / 'solve_rows_all_omp.exe')
zf = zipfile.ZipFile(r'C:\Users\81808\.openclaw\gvqcc\research\gvqcc-20261216\Chemistry_3166_verified_dfthcsos.zip')
prefix = [n for n in zf.namelist() if n.endswith('submission.npz')][0][:-len('submission.npz')]

def solve_bank_u18(k):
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

    # Start at U18 = base17 (8) + ph1[:10] (10) -> dim=18, n_free=28! (468x boost on |S|=29!)
    F0 = rx(F, 0)
    Bf = bs([F0]); U18 = [F0]
    for v in [rx(G1[j], 0) for j in range(17)] + [rx(G1[17+w], 0) for w in ph1[:10]]:
        if red(Bf, v)[0] != 0: add(Bf, v); U18.append(v)
    assert len(U18) == 18
    assert len(bs(U18 + q6_v0)) == 24

    B_full18 = bs(U18 + q6_v0); V28 = []
    for v in B_pre:
        if red(B_full18, v)[0] != 0:
            add(B_full18, v, 1 << (24 + len(V28))); V28.append(v)
    assert len(V28) == 28
    def c28(v):
        r, c = red(B_full18, v); assert r == 0; return c >> 24

    B77 = {k_: (v0, m) for k_, (v0, m) in B_full18.items()}
    for y in range(77):
        if red(B77, 1 << y)[0] != 0: add(B77, 1 << y, 0)
    piC = [red(B77, 1 << y)[1] >> 24 for y in range(77)]
    for v in B_pre: assert apply(piC, v) == c28(v)

    def run_guided_step(U_cur, X_cur, S_ys, max_out=512, mode=0, seed=1):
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
            xs = X_cur[y][:256]
            lines.append(f"{len(xs)} " + " ".join(f"{x:x}" for x in xs))
        res = subprocess.run([GUIDED], input=("\n".join(lines) + "\n").encode(), capture_output=True, check=True)
        out_hits = []
        for ln in res.stdout.decode().splitlines():
            sc_s, a_s, b_s, cp_s = ln.split()
            out_hits.append((float(sc_s), int(a_s, 16), int(b_s, 16), int(cp_s, 16)))
        return out_hits, res.stderr.decode().strip()

    def run_guided_batch(insts, S_ys, max_out=64, sc_cut=-100.0):
        if not insts: return {}
        res_map = {}
        hdr_pre = " ".join(f"{x:x}" for x in pi_pre)
        hdr_C = " ".join(f"{x:x}" for x in piC)
        BS_G = 512
        for start in range(0, len(insts), BS_G):
            chunk = insts[start:start+BS_G]
            lines = [hdr_pre, hdr_C, str(len(chunk))]
            for U_cur, X_cur in chunk:
                d = len(U_cur)
                lines.append(f"{d} {len(S_ys)} {max_out} {sc_cut:.4f}")
                for u in U_cur: lines.append(f"{u & M64:x} {u >> 64:x}")
                for y in S_ys:
                    xs = X_cur[y][:128]
                    lines.append(f"{len(xs)} " + " ".join(f"{x:x}" for x in xs))
            out = subprocess.run([GUIDED_BATCH], input=("\n".join(lines) + "\n").encode(), capture_output=True, check=True).stdout.decode()
            for ln in out.splitlines():
                idx_s, sc_s, a_s, b_s, cp_s = ln.split()
                res_map.setdefault(start + int(idx_s), []).append((float(sc_s), int(a_s, 16), int(b_s, 16), int(cp_s, 16)))
        return res_map

    covers = find_min_covers(B_pre, bad_m, trials=(200000 if k == 8 else 80000), max_w=(30 if k == 6 else 31), seed=42+k)
    S_cands = []
    for v76, w in covers:
        if red(B_pre_dict, v76)[0] == 0: S_cands.append((v76, w))
        elif red(B_pre_dict, v76 | (1<<76))[0] == 0: S_cands.append((v76 | (1<<76), w))
    print(f"Bank {k}: {len(S_cands)} S_cands (w<={30 if k == 6 else 31}), wts={[w for _,w in S_cands]}", flush=True)

    # Solve & cache X28 on the single best min-weight S_cand[0] (29 rows on Bank 6, 30 on Bank 4)!
    cache_p = SCRATCH / f'X28_bank{k}.pkl'
    X_all = pickle.loads(cache_p.read_bytes()) if cache_p.is_file() else {}
    def ensure_rows(sv):
        need_ys = sorted(set(ids(sv & C76)) - set(X_all.keys()))
        if not need_ys: return
        print(f"  Solving X28 (n_free=28) on {len(need_ys)} rows for Bank {k} (~{len(need_ys)*9.5:.0f}s, will cache to {cache_p.name})...", flush=True)
        ts = time.time()
        V_G1_wires = list(range(17)) + [17 + w for w in pool]
        fms = [0] * 28
        for w in V_G1_wires:
            rem, coef = red(B_full18, rx(G1[w], 0)); assert rem == 0
            for f in range(28):
                if (coef >> (24 + f)) & 1: fms[f] |= (1 << w)
        L24 = [proj22(sum((((R1[j]>>w)&1)<<j) for j in range(30))) for w in range(128)]
        lines = [f"28 {len(m23_1)} {len(mix1)} {len(need_ys)}"]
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
        print(f"  Cached {len(X_all)} X28 rows in {time.time()-ts:.1f}s!", flush=True)

    def try_extend_to_T7(U_start, g_start, sv):
        T7 = q6_v0 + [sv]
        budget = [16]
        def dfs(U, gates):
            if budget[0] <= 0: return None, None
            rem = [v for v in T7 if red(bs(U), v)[0] != 0]
            if not rem: return U, gates
            budget[0] -= 1
            H_P = orth(U + T7, 77); H_Q = new_duals(U, T7)
            d_u = len(U)
            ms = 3 if d_u <= 26 else 2
            mode = 0 if d_u <= 26 else 256
            sols = run_bilin0(U, H_P, H_Q, max_sols=ms, mode=mode, seed=d_u*31+k)
            seen_next = set()
            for a, b in sols:
                p = apply(U, a) & apply(U, b)
                Un = U + [p]
                sk = span_key(Un)
                if sk in seen_next: continue
                seen_next.add(sk)
                res = dfs(Un, gates + [(a, b, p)])
                if res[0] is not None: return res
            return None, None
        return dfs(list(U_start), list(g_start))

    def try_emit(U_ext, gates_ext, X_fin, sv, sw, b0, ps, S_ys):
        jp_path = SCRATCH / f'jackpot_bank{k}.pkl'
        jp_path.write_bytes(pickle.dumps((U_ext, gates_ext, X_fin, sv, sw, b0, ps, S_ys)))
        print(f"    Saved jackpot (dim={len(U_ext)}, |S|={len(S_ys)}) to {jp_path.name}", flush=True)
        nS = len(S_ys)
        rng_em = random.Random(1000 + k)
        def check_chosen_x(cx):
            Lb_28_ = [sum((((cx[y] >> f) & 1) << yi) for yi, y in enumerate(S_ys)) for f in range(28)]
            Lb_pi_ = [apply(Lb_28_, piC[y]) for y in range(77)]
            g_tmp = G_z[:]
            for wi in pool:
                dv = apply(Lb_pi_, rx(G1[17+wi], 0))
                for yi, y in enumerate(S_ys):
                    if (dv >> yi) & 1: g_tmp[17+wi] ^= (1 << (16*y + cb))
            for wi in sorted(m23_1):
                g_tmp[17+wi] = apply(g_tmp, M1[wi][4]) & apply(g_tmp, M1[wi][5])
            Acb = bs([rx(v, cb) & C76 for v in g_tmp])
            Dt = delta(k)[:]
            for ti in mix1:
                p = apply(g_tmp, M1[ti][4]) & apply(g_tmp, M1[ti][5])
                for j in ids(S1[ti]): Dt[j] ^= p
            for j in range(30): Dt[j] ^= apply(g_tmp, R1[j] & ((1<<(17+nh))-1))
            zm = [0, 0]
            for y in range(76):
                v30 = sum(((rx(Dt[j], cb) >> y) & 1) << j for j in range(30))
                r, cm = red(Bzn2, v30)
                if r != 0: return False
                if cm & 1: zm[0] |= (1 << y)
                if cm & 2: zm[1] |= (1 << y)
            return red(Acb, zm[0])[0] == 0 and red(Acb, zm[1])[0] == 0

        valid_cxs = []
        seen_cx = set()
        for tr in range(256):
            cx = {y: (X_fin[y][0] if tr == 0 else rng_em.choice(X_fin[y])) for y in S_ys}
            key = tuple(cx[y] for y in S_ys)
            if key in seen_cx: continue
            seen_cx.add(key)
            if check_chosen_x(cx):
                valid_cxs.append(cx)
                if len(valid_cxs) >= 8: break
        print(f"    Found {len(valid_cxs)} A_cb-valid chosen_x(s) in {len(seen_cx)} trials!", flush=True)
        if not valid_cxs:
            return None

        m1_gates = None
        for attempt, chosen_x in enumerate(valid_cxs):
            Lb_28 = [sum((((chosen_x[y] >> f) & 1) << yi) for yi, y in enumerate(S_ys)) for f in range(28)]
            Lb_pi = [apply(Lb_28, piC[y]) for y in range(77)]
            def eval_Lb(v77):
                return apply(Lb_pi, v77)
            for u in U_ext: assert eval_Lb(u) == 0
            assert eval_Lb(ps) == (1 << nS) - 1
            W = [(u, 0) for u in U_ext] + [(ps, (1 << nS) - 1)]
            cur_gates = []
            ok_walk = True
            while len(W) < 52:
                d_cur = len(W)
                W0 = [v0 for v0, _ in W]
                H_Q = new_duals(W0, B_pre)
                piQ = [sum(((r >> y) & 1) << ri for ri, r in enumerate(H_Q)) for y in range(77)]
                M_tot = 25 + nS
                w_s0 = [sum((((v0 >> y) & 1) << yi) for yi, y in enumerate(S_ys)) for v0, _ in W]
                w_scb = [w_s0[i] ^ W[i][1] for i in range(d_cur)]
                glines = [f"{d_cur} {M_tot} 4 {4096 if d_cur <= 34 else 256} {3000 + attempt * 997 + d_cur * 17 + k:x}"]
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
                    print(f"    graph(L_b) attempt {attempt} missed at d={d_cur}", flush=True)
                    ok_walk = False; break
                a, b = gsols[0]
                p0 = apply(W0, a) & apply(W0, b)
                dv = (apply(w_scb, a) & apply(w_scb, b)) ^ (apply(w_s0, a) & apply(w_s0, b))
                assert apply(pi_pre, p0) == 0 and dv == eval_Lb(p0)
                W.append((p0, dv)); cur_gates.append((a, b, p0, dv))
            if ok_walk:
                m1_gates = cur_gates
                print(f"    graph(L_b) COMPLETED all 52 dims on attempt {attempt}!! ({len(m1_gates)} m1 gates)", flush=True)
                break
        if m1_gates is None:
            return None

        pg = Program(k, B0)
        for wi in low1: _, a, b, _, _, _ = M1[wi]; pg.mul(a, b, f'low_{wi}')
        for wi in ph1[:10]: _, a, b, _, _, _ = M1[wi]; pg.mul(a, b, f'ph_{wi}')
        U_1219 = [high(u) for u in U18]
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
        L_exact = [XX(g1_to_new[w] for w in ids(R1[j] & ((1 << (17 + nh)) - 1))) for j in range(30)]
        rem_cb = [rx(pg.delta[j] ^ L_exact[j], cb) & C76 for j in range(30)]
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

    def attach_b0(U_cur, X_cur, sv, S_ys):
        UQ = [v[0] for v in bs(U_cur + q6_v0).values()]
        B_uqs = bs(UQ + [sv])
        Bs = {}; b_nulls = []
        for idx, u in enumerate(UQ):
            r, m = red(Bs, apply(pi_pre, sv & u), 1 << idx, add=True)
            if r == 0: b_nulls.append(m)
        if not b_nulls: return []
        c_sv = c28(sv)
        nb = len(b_nulls)
        b_vecs = [apply(UQ, m) for m in b_nulls]
        p_vecs = [sv & bv for bv in b_vecs]
        c_vecs = [c28(pv) for pv in p_vecs]
        S_ord = sorted(S_ys, key=lambda y: len(X_cur[y]))
        out = []; seen_cps = set()
        for cm in range(1, min(1 << nb, 256)):
            cps = 0; mm = cm
            while mm:
                lsb = mm & -mm; j = lsb.bit_length() - 1; mm ^= lsb
                cps ^= c_vecs[j]
            ck = min(cps, cps ^ c_sv)
            if ck in seen_cps: continue
            ok = True
            for y in S_ord:
                if not any(((cps & x).bit_count() & 1) == 1 for x in X_cur[y]):
                    ok = False; break
            if not ok: continue
            ps = 0; b0 = 0; mm = cm
            while mm:
                lsb = mm & -mm; j = lsb.bit_length() - 1; mm ^= lsb
                ps ^= p_vecs[j]; b0 ^= b_vecs[j]
            if red(B_uqs, ps)[0] != 0:
                seen_cps.add(ck)
                Xp = {y: [x for x in X_cur[y] if ((cps & x).bit_count() & 1) == 1] for y in S_ys}
                out.append((true_sc(Xp, S_ys), b0, ps, Xp))
        return out

    jp_path = SCRATCH / f'jackpot_bank{k}.pkl'
    if '--from-jackpot' in sys.argv and jp_path.is_file():
        print(f"Loading saved jackpot from {jp_path.name}...", flush=True)
        return try_emit(*pickle.loads(jp_path.read_bytes()))

    # Put S_cands[5] FIRST on Bank 6 (already cached in X28_bank6.pkl and hits full U31 at idx=12)!
    if k == 6 and len(S_cands) >= 6:
        cand_list = [S_cands[5], S_cands[4], S_cands[0], S_cands[1], S_cands[2], S_cands[3]]
    else:
        cand_list = S_cands[:10]

    tot_u24s_all = 0; tot_dir24_all = 0
    for ci, (sv, sw) in enumerate(cand_list):
        ensure_rows(sv)
        S_ys = list(ids(sv & C76))
        c_sv = c28(sv)
        T7 = q6_v0 + [sv]
        X0 = {y: [x for x in X_all[y] if ((c_sv & x).bit_count() & 1) == 0] for y in S_ys}
        if not all(X0[y] for y in S_ys): continue
        print(f"\n=== U18 (n_free=28!) Cand[{ci}] |S|={sw}: avg0(U18)={sum(len(X0[y]) for y in S_ys)/sw:.2f} ===", flush=True)

        # Step -1 (d=18->19): find ALL ~85 distinct U19s from U18!
        t0 = time.time()
        hm1, stm1 = run_guided_step(U18, X0, S_ys, max_out=512, mode=0, seed=1)
        b19 = []; s19 = set()
        for sc, a, b, cp in hm1:
            p = apply(U18, a) & apply(U18, b)
            U19 = U18 + [p]; sk = span_key(U19)
            if sk in s19: continue
            s19.add(sk)
            X19 = {y: [x for x in X0[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
            av = sum(len(X19[y]) for y in S_ys) / sw
            b19.append((av, sc, U19, [(a, b, p)], X19))
        b19.sort(key=lambda t: -t[0])
        print(f"  U18 -> U19 ({time.time()-t0:.1f}s): {len(b19)} DISTINCT U19s! Top 6 avg0={[round(t[0],2) for t in b19[:6]]}", flush=True)

        # Step 0 (d=19->20) BATCH across ALL guided U19s!
        t1 = time.time()
        h0_map = run_guided_batch([(b19[i][2], b19[i][4]) for i in range(len(b19))], S_ys, max_out=128, sc_cut=-2.5)
        b20_raw = []; b20_b0 = []; s20 = set(); s20b = set()
        for i19, hits in h0_map.items():
            _, _, U19, g19, X19 = b19[i19]
            for sc, a, b, cp in hits:
                p = apply(U19, a) & apply(U19, b)
                U20 = U19 + [p]; uk = span_key(U20)
                if uk in s20: continue
                s20.add(uk)
                X20 = {y: [x for x in X19[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                b20_raw.append((sc, U20, g19 + [(a, b, p)], X20))
                for scp, b0, ps, Xp in attach_b0(U20, X20, sv, S_ys):
                    sk = (uk, c28(ps))
                    if sk in s20b: continue
                    s20b.add(sk)
                    b20_b0.append((scp, U20, g19 + [(a, b, p)], b0, ps, Xp))
        b20_raw.sort(key=lambda t: -t[0]); b20_b0.sort(key=lambda t: -t[0])
        print(f"  U19 -> U20 ({time.time()-t1:.1f}s): {len(b20_raw)} U20_raw, {len(b20_b0)} (U20,b0) (best sc={b20_b0[0][0]:.2f})" if b20_b0 else "  U20_b0: 0", flush=True)

        sc1_cut = -8.2 if sw <= 30 else -9.2
        sc2_cut = -14.0 if sw <= 30 else -15.2

        # Step 1 (d=20->21) BATCH -> unified SUPER-GOLD (U21, b0)!
        t2 = time.time()
        u21_best = {}
        h1a_map = run_guided_batch([(t[1], t[5]) for t in b20_b0[:4500]], S_ys, max_out=64, sc_cut=sc1_cut)
        for idx0, hits in h1a_map.items():
            scp, U20, g20, b0, ps, Xp = b20_b0[idx0]
            for sc, a, b, cp in hits:
                p = apply(U20, a) & apply(U20, b)
                U21 = U20 + [p]; sk = (span_key(U21), c28(ps))
                if sk not in u21_best or sc > u21_best[sk][0]:
                    X21 = {y: [x for x in Xp[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                    u21_best[sk] = (sc, U21, g20 + [(a, b, p)], b0, ps, X21)
        h1b_map = run_guided_batch([(t[1], t[3]) for t in b20_raw[:1500]], S_ys, max_out=48, sc_cut=-2.8)
        b21_raw = []; s21r = set()
        for idx0, hits in h1b_map.items():
            sc0, U20, g20, X20 = b20_raw[idx0]
            for sc, a, b, cp in hits:
                p = apply(U20, a) & apply(U20, b)
                U21 = U20 + [p]; uk = span_key(U21)
                if uk in s21r: continue
                s21r.add(uk)
                X21 = {y: [x for x in X20[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                b21_raw.append((sc, U21, g20 + [(a, b, p)], X21))
        b21_raw.sort(key=lambda t: -t[0])
        for sc1, U21, g21, X21 in b21_raw[:25000]:
            uk = span_key(U21)
            for scp, b0, ps, Xp in attach_b0(U21, X21, sv, S_ys):
                if scp < sc1_cut: continue
                sk = (uk, c28(ps))
                if sk not in u21_best or scp > u21_best[sk][0]:
                    u21_best[sk] = (scp, U21, g21, b0, ps, Xp)
        b21_list = sorted(u21_best.values(), key=lambda t: -t[0])
        print(f"  U20 -> U21 ({time.time()-t2:.1f}s): {len(b21_list)} SUPER-GOLD (U21,b0) (sc1 >= {sc1_cut}! best sc1={b21_list[0][0]:.2f})" if b21_list else "  U21_b0: 0", flush=True)
        if not b21_list: continue

        # Step 2 (d=21->22) BATCH on top 14,000 SUPER-GOLD (U21,b0)!
        t3 = time.time()
        n_exp = min(len(b21_list), 14000)
        u2_groups = {}; s22 = set()
        h2_map = run_guided_batch([(b21_list[i][1], b21_list[i][5]) for i in range(n_exp)], S_ys, max_out=48, sc_cut=sc2_cut)
        for idx1, hits in h2_map.items():
            sc1, U21, g21, b0, ps, X21p = b21_list[idx1]
            for sc, a, b, cp in hits:
                p = apply(U21, a) & apply(U21, b)
                U22 = U21 + [p]; uk = span_key(U22); sk = (uk, c28(ps))
                if sk in s22: continue
                s22.add(sk)
                X22 = {y: [x for x in X21p[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                u2_groups.setdefault(uk, []).append((sc, U22, g21 + [(a, b, p)], b0, ps, X22))
        if not u2_groups:
            print(f"  U21 -> U22 ({time.time()-t3:.1f}s): 0!", flush=True)
            continue
        u2_sorted = sorted(u2_groups.items(), key=lambda kv: -max(x[0] for x in kv[1]))
        u2_keys = [kv[0] for kv in u2_sorted]
        u2_list = [kv[1][0][1] for kv in u2_sorted]
        print(f"  U21 -> U22 ({time.time()-t3:.1f}s): {len(u2_list)} SUPER-HIGH-SCORE unique U22s (sc2 >= {sc2_cut}! best sc2={u2_sorted[0][1][0][0]:.2f})", flush=True)

        # FAST LANE A: Direct U22 -> U23 -> U24 -> U25 -> T7 (M=45, 95% -> U32!) on top 2,500 U22s!
        tfa = time.time()
        top_u2 = [kv[1][0] for kv in u2_sorted[:2500]]
        h3a_map = run_guided_batch([(t[1], t[5]) for t in top_u2], S_ys, max_out=16, sc_cut=-18.5)
        b23a = []; s23a = set()
        for i2, hits in h3a_map.items():
            sc2, U2, g2, b0, ps, X2 = top_u2[i2]
            for sc, a, b, cp in hits:
                p = apply(U2, a) & apply(U2, b)
                U23 = U2 + [p]; sk = span_key(U23)
                if sk in s23a: continue
                s23a.add(sk)
                X23 = {y: [x for x in X2[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                b23a.append((sc, U23, g2 + [(a, b, p)], b0, ps, X23))
        b23a.sort(key=lambda t: -t[0])
        print(f"  Fast Lane A (U22->U23 direct, {time.time()-tfa:.1f}s): {len(b23a)} unique U23s" + (f" (best sc3={b23a[0][0]:.2f})" if b23a else ""), flush=True)
        if b23a:
            # Check U23 -> T7 (M=47, 1/48) -> U30!
            h23t = run_tunnel_batch([t[1] for t in b23a[:512]], T7, max_sols=1)
            print(f"    U23 -> T7 (M=47, 1/48): {len(h23t)}/{min(len(b23a),512)} hit!!", flush=True)
            for i23, (a, b) in h23t.items():
                sc3, U23, g23, b0, ps, X23 = b23a[i23]
                q1 = apply(U23, a) & apply(U23, b)
                U30, g30 = try_extend_to_T7(U23 + [q1], g23 + [(a, b, q1)], sv)
                if U30 is not None:
                    res = try_emit(U30, g30, X23, sv, sw, b0, ps, S_ys)
                    if res is not None: return res
            # Direct Step 4 (U23 -> U24) BATCH -> U24 -> T7 (M=46, 1/6 -> U31) AND U24 -> U25 -> T7 (M=45, 95% -> U32!)
            h4a_map = run_guided_batch([(t[1], t[5]) for t in b23a[:512]], S_ys, max_out=16, sc_cut=-28.0)
            b24a = []; s24a = set()
            for i3, hits in h4a_map.items():
                sc3, U23, g23, b0, ps, X23 = b23a[i3]
                for sc, a, b, cp in hits:
                    p = apply(U23, a) & apply(U23, b)
                    U24 = U23 + [p]; sk = span_key(U24)
                    if sk in s24a: continue
                    s24a.add(sk)
                    X24 = {y: [x for x in X23[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                    b24a.append((sc, U24, g23 + [(a, b, p)], b0, ps, X24))
            b24a.sort(key=lambda t: -t[0])
            tot_dir24_all += len(b24a)
            print(f"    Direct U23 -> U24: {len(b24a)} unique U24s (cum={tot_dir24_all})!!", flush=True)
            if b24a:
                h24t = run_tunnel_batch([t[1] for t in b24a], T7, max_sols=1)
                print(f"    U24 -> T7 (M=46, 1/6!): {len(h24t)}/{len(b24a)} hit!!", flush=True)
                for i24, (a, b) in h24t.items():
                    sc4, U24, g24, b0, ps, X24 = b24a[i24]
                    q1 = apply(U24, a) & apply(U24, b)
                    U31, g31 = try_extend_to_T7(U24 + [q1], g24 + [(a, b, q1)], sv)
                    if U31 is not None:
                        res = try_emit(U31, g31, X24, sv, sw, b0, ps, S_ys)
                        if res is not None: return res
                # Direct Step 5 (U24 -> U25) -> U25 -> T7 (M=45, ~95% -> U32, still paid=201!!)
                b25a = []; s25a = set()
                for sc4, U24, g24, b0, ps, X24 in b24a[:64]:
                    h5, _ = run_guided_step(U24, X24, S_ys, max_out=16, mode=0, seed=7)
                    for sc5, a5, b5, cp5 in h5:
                        p5 = apply(U24, a5) & apply(U24, b5)
                        U25 = U24 + [p5]; sk = span_key(U25)
                        if sk in s25a: continue
                        s25a.add(sk)
                        X25 = {y: [x for x in X24[y] if ((cp5 & x).bit_count() & 1) == 0] for y in S_ys}
                        b25a.append((sc5, U25, g24 + [(a5, b5, p5)], b0, ps, X25))
                if b25a:
                    print(f"    Direct U24 -> U25: {len(b25a)} unique U25s -> U25->T7 (M=45, 95%!)...", flush=True)
                    h25t = run_tunnel_batch([t[1] for t in b25a], T7, max_sols=1)
                    print(f"    U25 -> T7 (M=45, 95%!): {len(h25t)}/{len(b25a)} hit!!", flush=True)
                    for i25, (a, b) in h25t.items():
                        sc5, U25, g25, b0, ps, X25 = b25a[i25]
                        q1 = apply(U25, a) & apply(U25, b)
                        U32, g32 = try_extend_to_T7(U25 + [q1], g25 + [(a, b, q1)], sv)
                        if U32 is not None:
                            res = try_emit(U32, g32, X25, sv, sw, b0, ps, S_ys)
                            if res is not None: return res

        # GUARANTEED LANE B: Batch Q6-Tunnel on ALL SUPER-HIGH-SCORE U22s (sc2 >= -12.3)!
        tt = time.time(); tot_hits = 0; seen_u23s = set()
        BS = 256
        for start in range(0, len(u2_list), BS):
            end = min(start + BS, len(u2_list))
            hits_map = run_tunnel_batch(u2_list[start:end], T7, max_sols=1)
            for rel_idx, (a, b) in hits_map.items():
                uk = u2_keys[start + rel_idx]
                U2 = u2_groups[uk][0][1]
                q1 = apply(U2, a) & apply(U2, b)
                U23s = U2 + [q1]; sk23 = span_key(U23s)
                if sk23 in seen_u23s: continue
                seen_u23s.add(sk23)
                for sc2, _, g2, b0, ps, X2 in sorted(u2_groups[uk], key=lambda t: -t[0]):
                    tot_hits += 1
                    g23s = g2 + [(a, b, q1)]
                    print(f"  *** U18 SUPER Q6-TUNNEL HIT #{tot_hits} at {start+rel_idx}/{len(u2_list)} ({time.time()-tt:.1f}s)! sc2={sc2:.2f}, avg={sum(len(X2[y]) for y in S_ys)/sw:.2f} ***", flush=True)
                    h_dbl = run_tunnel_batch([U23s], T7, max_sols=1)
                    if h_dbl:
                        ad, bd = h_dbl[0]; q2 = apply(U23s, ad) & apply(U23s, bd)
                        U29, g29 = try_extend_to_T7(U23s + [q2], g23s + [(ad, bd, q2)], sv)
                        if U29 is not None:
                            res = try_emit(U29, g29, X2, sv, sw, b0, ps, S_ys)
                            if res is not None: return res
                    h3, st3 = run_guided_step(U23s, X2, S_ys, max_out=256, mode=0, seed=5)
                    print(f"    Step 3 (d=23->24): {st3}, got {len(h3)}", flush=True)
                    if not h3: continue
                    u24_c = []; s4 = set()
                    for sc3, a3, b3, cp3 in h3:
                        p3 = apply(U23s, a3) & apply(U23s, b3)
                        U24s = U23s + [p3]; sk4 = span_key(U24s)
                        if sk4 in s4: continue
                        s4.add(sk4)
                        X3 = {y: [x for x in X2[y] if ((cp3 & x).bit_count() & 1) == 0] for y in S_ys}
                        u24_c.append((sc3, U24s, g23s + [(a3, b3, p3)], X3))
                    tot_u24s_all += len(u24_c)
                    h24 = run_tunnel_batch([c[1] for c in u24_c], T7, max_sols=1)
                    print(f"    Path A d=24->25 (M=47, cum_U24*={tot_u24s_all}): {len(h24)}/{len(u24_c)} hit T7!!", flush=True)
                    for i24, (a4, b4) in h24.items():
                        sc3, U24s, g24s, X3 = u24_c[i24]
                        p4 = apply(U24s, a4) & apply(U24s, b4)
                        U30, g30 = try_extend_to_T7(U24s + [p4], g24s + [(a4, b4, p4)], sv)
                        if U30 is not None:
                            res = try_emit(U30, g30, X3, sv, sw, b0, ps, S_ys)
                            if res is not None: return res
                    u25_c = []; s5 = set()
                    for sc3, U24s, g24s, X3 in u24_c[:20]:
                        h4, _ = run_guided_step(U24s, X3, S_ys, max_out=32, mode=0, seed=6)
                        for sc4, a4, b4, cp4 in h4:
                            p4 = apply(U24s, a4) & apply(U24s, b4)
                            U25s = U24s + [p4]; sk5 = span_key(U25s)
                            if sk5 in s5: continue
                            s5.add(sk5)
                            X4 = {y: [x for x in X3[y] if ((cp4 & x).bit_count() & 1) == 0] for y in S_ys}
                            u25_c.append((sc4, U25s, g24s + [(a4, b4, p4)], X4))
                    if u25_c:
                        h25 = run_tunnel_batch([c[1] for c in u25_c[:64]], T7, max_sols=1)
                        print(f"    Path B d=25->26 (M=46, 50%!): {len(h25)}/{min(len(u25_c),64)} hit T7!!", flush=True)
                        for i25, (a5, b5) in h25.items():
                            sc4, U25s, g25s, X4 = u25_c[i25]
                            p5 = apply(U25s, a5) & apply(U25s, b5)
                            U31, g31 = try_extend_to_T7(U25s + [p5], g25s + [(a5, b5, p5)], sv)
                            if U31 is not None:
                                res = try_emit(U31, g31, X4, sv, sw, b0, ps, S_ys)
                                if res is not None: return res
            if end % 512 == 0 or end == len(u2_list):
                print(f"    ...scanned {end}/{len(u2_list)} SUPER U22s ({time.time()-tt:.1f}s), hits={tot_hits}, cum_U24*={tot_u24s_all}, cum_dir24={tot_dir24_all}", flush=True)
    return None

if __name__ == '__main__':
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    solve_bank_u18(k)
