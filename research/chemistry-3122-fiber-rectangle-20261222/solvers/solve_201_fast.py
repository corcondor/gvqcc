import sys, zipfile, subprocess, time, random, pickle, math
from collections import Counter
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\research\gdrive_14Ihjh\extracted\ANGLE\Research\Endpoint')
from inner import *

C76 = (1 << 76) - 1; M64 = (1 << 64) - 1
SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch')
BILIN = str(SCRATCH / 'bilin_omp.exe')
GUIDED = str(SCRATCH / 'guided_bilin_omp.exe')
SOLVE_ALL = str(SCRATCH / 'solve_rows_all_omp.exe')
zf = zipfile.ZipFile(r'C:\Users\81808\.openclaw\gvqcc\research\gvqcc-20261216\Chemistry_3166_verified_dfthcsos.zip')
prefix = [n for n in zf.namelist() if n.endswith('submission.npz')][0][:-len('submission.npz')]

def express(B, x):
    a, u = red(B, x)
    assert not a, f'not in span: rem_wt={a.bit_count()}, dim={len(B)}'
    return u
def high(t): return XX((65535 << (16 * j)) for j in ids(t)) & F
def mixmask(x, m): return XX(1 << (16 * i + x) for i in ids(m))
def one(s): return (s & -s).bit_length() - 1

class Program:
    def __init__(pg, k, B0):
        pg.k = k; pg.ix = list(B0); pg.W = bs(pg.ix)
        pg.head = []; pg.tail = []; pg.delta = delta(k)[:]
    def mul(pg, a, b, label):
        x, y = express(pg.W, a), express(pg.W, b)
        assert not (x < 2 or y < 2 or (x ^ y) < 2), f'trivial mul {label}'
        pg.head.append((x, y, label))
        assert add(pg.W, a & b, 1 << len(pg.ix))[0], f'dep mul {label}'
        pg.ix.append(a & b)
    def pay(pg, a, b, s, label):
        u, v = express(pg.W, a), express(pg.W, b)
        for i in ids(s): pg.delta[i] ^= a & b
        if min(u, v, u ^ v) <= 1:
            print('affine!', label); return
        pg.tail.append((u, v, s, label))
    def finish(pg):
        pg.free = [express(pg.W, z) for z in pg.delta]
        assert len(pg.head) <= 82
        return pg

class Emit:
    def __init__(sf):
        sf.ops = []
        sf.D = [11 + i * 7 + j for i in range(5) for j in range(6)]
        sf.w = [None] + list(range(11)) + [17 + i * 7 for i in range(5)] + list(range(46, 128))
        sf.tag = [Op(33, (i - 1, i)) for i in sf.w[12:17]]
    def prod(sf, u, v, t, phase=False):
        W = sf.w; O = sf.ops
        a = one(u & ~1)
        sw = (v >> a) & 1
        if sw: v ^= u
        b = one(v & ~1)
        assert a >= 1 and b >= 1 and a != b
        pre = []
        def adj(x, j):
            if x & 1: pre.append(Op(17, (W[j],)))
            for h in ids(x & ~(1 | (1 << j))): pre.append(Op(33, (W[h], W[j])))
        adj(u, a); adj(v, b)
        if sw: pre.append(Op(33, (W[a], W[b])))
        O.extend(pre)
        if phase: O.append(Op(160, (W[a], W[b]), None, 0))
        else: O.append(Op(49, (W[a], W[b], t)))
        O.extend(reversed(pre))
    def compile(sf, pg):
        O = sf.ops; W = sf.w
        O.extend(sf.tag)
        for i, (u, v, label) in enumerate(pg.head): sf.prod(u, v, W[17 + i])
        for j, v in enumerate(pg.free):
            if v & 1: O.append(Op(17, (sf.D[j],)))
            for h in ids(v & ~1): O.append(Op(33, (W[h], sf.D[j])))
        for u, v, s, label in pg.tail:
            p = one(s); D = sf.D
            fan = [Op(33, (D[p], D[j])) for j in ids(s ^ (1 << p))]
            O.extend(fan); sf.prod(u, v, D[p]); O.extend(reversed(fan))
        for i in reversed(range(len(pg.head))):
            u, v, label = pg.head[i]
            O.append(Op(80, (W[17 + i],), 0))
            sf.prod(u, v, None, True)
        O.extend(sf.tag)
        t = load(pg.k); t.ops = O
        t.header = tuple(1 + max(max(g.wires) for g in O) if i == 1 else z for i, z in enumerate(t.header))
        return NativeKMB.parse(t.to_bytes())

def find_min_covers(B_pre, target, trials=30000, max_w=34, seed=0):
    Bb = {}; nulls = []
    for idx, v in enumerate(B_pre):
        r, m = red(Bb, v & target, 1 << idx, add=True)
        if r == 0: nulls.append(m)
    r, part = red(Bb, target); assert r == 0
    v0 = XX(B_pre[i] for i in ids(part)) & C76
    ns = [XX(B_pre[i] for i in ids(nm)) & C76 for nm in nulls]
    out_ys = list(ids(C76 ^ target))
    rng = random.Random(seed); found = {}
    for tr in range(trials):
        rng.shuffle(out_ys)
        B = {}
        for nv in ns:
            x = nv
            for pos in out_ys:
                if (x >> pos) & 1:
                    if pos in B: x ^= B[pos]
                    else: B[pos] = x; break
        cur = v0
        for pos in out_ys:
            if ((cur >> pos) & 1) and pos in B: cur ^= B[pos]
        if cur.bit_count() <= max_w: found[cur] = cur.bit_count()
        for bv in B.values():
            c2 = cur ^ bv
            if c2.bit_count() <= max_w: found[c2] = c2.bit_count()
    return sorted(found.items(), key=lambda x: x[1])

def new_duals(U, T_vecs):
    HU = orth(U, 77); HT = bs(orth(U + T_vecs, 77))
    H_Q = []
    for h in HU:
        if red(HT, h)[0] != 0: add(HT, h); H_Q.append(h)
    return H_Q

def run_bilin(vecs, H_P, H_Q, max_sols=64, mode=0, seed=1):
    d = len(vecs); M = len(H_P)
    piP = [sum(((r >> y) & 1) << ri for ri, r in enumerate(H_P)) for y in range(77)]
    piQ = [sum(((r >> y) & 1) << ri for ri, r in enumerate(H_Q)) for y in range(77)]
    lines = [f"{d} {M} {max_sols} {mode} {seed:x}"]
    for i in range(d): lines.append(" ".join("0" if i == j else f"{apply(piP, vecs[i] & vecs[j]):x}" for j in range(d)))
    for i in range(d): lines.append(" ".join("0" if i == j else f"{apply(piQ, vecs[i] & vecs[j]):x}" for j in range(d)))
    out = subprocess.run([BILIN], input=("\n".join(lines) + "\n").encode(), capture_output=True, check=True).stdout.decode()
    return [(int(a, 16), int(b, 16)) for a, b in (ln.split() for ln in out.splitlines())]

def run_guided(vecs, pi_pre, H_Q, B_full20, X_cur, S_ys, max_out=256, mode=0, seed=1):
    d = len(vecs); M = 25; n_rows = len(S_ys)
    piQ = [sum(((r >> y) & 1) << ri for ri, r in enumerate(H_Q)) for y in range(77)]
    # Precompute symmetric P, Q, C matrices
    P_m = [[0]*d for _ in range(d)]
    Q_m = [[0]*d for _ in range(d)]
    C_m = [[0]*d for _ in range(d)]
    for i in range(1, d):
        for j in range(i + 1, d):
            p = vecs[i] & vecs[j]
            pv = apply(pi_pre, p)
            P_m[i][j] = P_m[j][i] = pv
            if pv == 0:
                Q_m[i][j] = Q_m[j][i] = apply(piQ, p)
                _, c = red(B_full20, p)
                C_m[i][j] = C_m[j][i] = c >> 26
            else:
                Q_m[i][j] = Q_m[j][i] = apply(piQ, p)
                # Note: C is bilinear ONLY on Vpre_0! When P(a,b)==0, linear combo of p_ij lies in Vpre_0!
                # Wait: we need a LINEAR map C77: F_2^77 -> F_2^26 that agrees with c26 on Vpre_0!!
                pass
    return None

def make_c26_linear(B_full20, V26, B_pre):
    # Extend the linear functional c26: Vpre_0 -> F_2^26 to a linear map on ALL of F_2^77!
    # Since Vpre_0 has dim 52 inside F_2^77, pick any complement and define 0 on complement.
    # For each bit f in 0..25, find dual vector h_f in F_2^77 such that h_f . v == (c26(v) >> f) & 1 for all v in B_pre!
    # Wait: even simpler! Build 52+25=77 basis of F_2^77: [U20(20), Q6(6), V26(26), comp(25)], invert 77x77!
    B77 = {}
    for idx, v in enumerate(B_full20): pass
    return None

def solve_bank_fast(k):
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

    # Build U20 with U20[0] == F0 = rx(F, 0) guaranteed!
    # IMPORTANT: keep IDENTICAL V26 basis order as solve_201_guided.py so X26_bank6.pkl matches 100%!!
    B_base_orig = [x[0] for x in bs([rx(G1[j], 0) for j in range(17)]).values()]
    U20_orig = B_base_orig + [rx(G1[17+w], 0) for w in ph1[:12]]
    B_full20 = bs(U20_orig + q6_v0); V26 = []
    for v in B_pre:
        if red(B_full20, v)[0] != 0:
            add(B_full20, v, 1 << (26 + len(V26))); V26.append(v)
    assert len(V26) == 26
    def c26(v):
        r, c = red(B_full20, v); assert r == 0; return c >> 26

    # Re-order U20 ONLY so U20[0] == rx(F, 0) (SAME span as U20_orig!)
    F0 = rx(F, 0)
    Bf = bs([F0]); U20 = [F0]
    for v in U20_orig:
        if red(Bf, v)[0] != 0: add(Bf, v); U20.append(v)
    assert len(U20) == 20 and all(red(bs(U20_orig), v)[0] == 0 for v in U20)

    # Extend c26 to a linear map piC[y] on ALL of F_2^77!
    B77 = {k_: (v0, m) for k_, (v0, m) in B_full20.items()}
    for y in range(77):
        if red(B77, 1 << y)[0] != 0: add(B77, 1 << y, 0)
    assert len(B77) == 77
    piC = [red(B77, 1 << y)[1] >> 26 for y in range(77)]
    # Verify piC agrees with c26 on ALL of B_pre!
    for v in B_pre:
        assert apply(piC, v) == c26(v)

    def run_guided_step(U_cur, X_cur, S_ys, max_out=256, mode=0, seed=1):
        d = len(U_cur); HQ = new_duals(U_cur, B_pre)
        piQ = [sum(((r >> y) & 1) << ri for ri, r in enumerate(HQ)) for y in range(77)]
        lines = [f"{d} 25 {len(S_ys)} {max_out} {mode} {seed:x}"]
        Pm = [[0]*d for _ in range(d)]
        Qm = [[0]*d for _ in range(d)]
        Cm = [[0]*d for _ in range(d)]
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

    # Find ALL small covers S_cands (min_w = 29 on Bank 6!)
    covers = find_min_covers(B_pre, bad_m, trials=40000, max_w=31, seed=42+k)
    S_cands = []
    for v76, w in covers:
        if red(B_pre_dict, v76)[0] == 0: S_cands.append((v76, w))
        elif red(B_pre_dict, v76 | (1<<76))[0] == 0: S_cands.append((v76 | (1<<76), w))
    print(f"Bank {k}: {len(S_cands)} S_cands with w<=31, min_w={S_cands[0][1]}, wts={[w for _,w in S_cands[:12]]}", flush=True)

    # Load or update X26 cache so ALL rows of top 12 S_cands are present!
    cache_p = SCRATCH / f'X26_bank{k}.pkl'
    X_all = pickle.loads(cache_p.read_bytes()) if cache_p.is_file() else {}
    need_ys = sorted(set(y for sv, _ in S_cands[:12] for y in ids(sv & C76)) - set(X_all.keys()))
    if need_ys:
        print(f"Computing {len(need_ys)} missing rows in X26 cache (have {len(X_all)})...", flush=True)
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
        ts = time.time()
        out = subprocess.run([SOLVE_ALL], input=("\n".join(lines)+"\n").encode(), capture_output=True, check=True).stdout.decode()
        for ln in out.splitlines():
            ps_s = ln.split(); y = int(ps_s[0])
            X_all[y] = [int(h, 16) for h in ps_s[2:] if int(h, 16) != 0]
        cache_p.write_bytes(pickle.dumps(X_all))
        print(f"Updated cache {cache_p.name} -> {len(X_all)} rows in {time.time()-ts:.2f}s!", flush=True)
    else:
        print(f"Loaded {cache_p.name} ({len(X_all)} rows, all needed rows cached!)", flush=True)

    def find_nontrivial_b0(U_cur, sv):
        # Find ALL nontrivial b0 in U_cur with ps = sv & b0 in Vpre_0 \ (U_cur + Q6 + <sv>)!
        B_uqs = bs(U_cur + q6_v0 + [sv])
        Bs = {}; b_nulls = []
        for idx, u in enumerate(U_cur):
            r, m = red(Bs, apply(pi_pre, sv & u), 1 << idx, add=True)
            if r == 0: b_nulls.append(m)
        res = []
        seen_cp = set()
        for cm in range(1, 1 << len(b_nulls)):
            b0 = apply(U_cur, XX(b_nulls[j] for j in ids(cm)))
            ps = sv & b0
            if red(B_uqs, ps)[0] != 0:
                cp = c26(ps)
                if cp not in seen_cp:
                    seen_cp.add(cp); res.append((b0, ps, cp))
        return res

    def try_emit(U_ext, gates_ext, X_fin, sv, sw, b0, ps, S_ys):
        # U_ext has dim 30 or 31, containing Q6 + [sv]
        chosen_x = {y: X_fin[y][0] for y in S_ys}
        nS = len(S_ys)
        Lb_basis = [0] * 26 + [sum((((chosen_x[y] >> f) & 1) << yi) for yi, y in enumerate(S_ys)) for f in range(26)]
        def eval_Lb(v77):
            _, coef = red(B_full20, v77)
            return apply(Lb_basis, coef)
        for u in U_ext: assert eval_Lb(u) == 0, "U_ext not in ker(L_b)!"
        assert eval_Lb(ps) == (1 << nS) - 1, "p_s not all 1s!"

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
            P_mat = [[0] * d_cur for _ in range(d_cur)]
            Q_mat = [[0] * d_cur for _ in range(d_cur)]
            for i in range(d_cur):
                for j in range(i + 1, d_cur):
                    p0 = W[i][0] & W[j][0]
                    p_pre = apply(pi_pre, p0)
                    dv_actual = (w_scb[i] & w_scb[j]) ^ (w_s0[i] & w_s0[j])
                    dv_want = eval_Lb(p0)
                    pv = p_pre | ((dv_actual ^ dv_want) << 25)
                    qv = apply(piQ, p0)
                    P_mat[i][j] = P_mat[j][i] = pv
                    Q_mat[i][j] = Q_mat[j][i] = qv
            for i in range(d_cur): glines.append(" ".join(f"{x:x}" for x in P_mat[i]))
            for i in range(d_cur): glines.append(" ".join(f"{x:x}" for x in Q_mat[i]))
            tsg = time.time()
            gout = subprocess.run([BILIN], input=("\n".join(glines) + "\n").encode(), capture_output=True, check=True).stdout.decode()
            gsols = [(int(a, 16), int(b, 16)) for a, b in (ln.split() for ln in gout.splitlines())]
            if not gsols:
                print(f"    graph(L_b) missed at d={d_cur}", flush=True); return None
            a, b = gsols[0]
            p0 = apply(W0, a) & apply(W0, b)
            dv = (apply(w_scb, a) & apply(w_scb, b)) ^ (apply(w_s0, a) & apply(w_s0, b))
            assert apply(pi_pre, p0) == 0 and dv == eval_Lb(p0)
            W.append((p0, dv)); m1_gates.append((a, b, p0, dv))
            print(f"    graph(L_b) d={d_cur}->{d_cur+1} OK ({time.time()-tsg:.2f}s)", flush=True)

        pg = Program(k, B0)
        for wi in low1:
            _, a, b, _, _, _ = M1[wi]; pg.mul(a, b, f'low_{wi}')
        for wi in ph1[:12]:
            _, a, b, _, _, _ = M1[wi]; pg.mul(a, b, f'ph_{wi}')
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
        g1_to_new = {}
        for j in range(17): g1_to_new[j] = B0[j]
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
            r, cm = red(Bzn2, v30)
            assert r == 0, f"Bank {k} row {y} residual not in span(s_zn2): {hex(r)}"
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
            assert out_w == addr + y + [0] * 82, f"Bank {k}: DATA MISMATCH!"
            assert not any(ph_w), f"Bank {k}: PHASE MISMATCH!"
        out_path = SCRATCH / f'angle_k_{k}_paid{paid}.kmb'
        out_path.write_bytes(t_out.to_bytes())
        print(f"\n============================================================", flush=True)
        print(f"*** BREAKTHROUGH!! Bank {k}: paid={paid} (was 202, -1!), width={t_out.header[1]}Q, exact fwd+rev PASS in {time.time()-t_start:.2f}s -> {out_path} ***", flush=True)
        print(f"============================================================\n", flush=True)
        return out_path

    def try_extend_to_T7(U_start, g_start, sv):
        T7 = q6_v0 + [sv]
        U = list(U_start); gates = list(g_start)
        while True:
            rem = [v for v in T7 if red(bs(U), v)[0] != 0]
            if not rem: return U, gates
            H_P = orth(U + T7, 77); H_Q = new_duals(U, T7)
            sols = run_bilin(U, H_P, H_Q, max_sols=2, mode=0 if len(U) <= 24 else 256, seed=len(U)*31+k)
            if not sols: return None, None
            a, b = sols[0]; p = apply(U, a) & apply(U, b)
            U.append(p); gates.append((a, b, p))

    # Main loop over min_w S_cands!
    for si, (sv, sw) in enumerate(S_cands[:12]):
        S_ys = list(ids(sv & C76))
        if not all(y in X_all for y in S_ys): continue
        c_sv = c26(sv)
        X0 = {y: [x for x in X_all[y] if ((c_sv & x).bit_count() & 1) == 0] for y in S_ys}
        lens0 = [len(X0[y]) for y in S_ys]
        print(f"\n=== S_cand[{si}] (|S|={sw}): after S==0 -> min={min(lens0)}, avg={sum(lens0)/len(S_ys):.2f} ===", flush=True)
        if min(lens0) == 0: continue

        # Step 1 (d=20 -> 21) EXHAUSTIVE in C! (~0.01s)
        t1 = time.time()
        hits1, st1 = run_guided_step(U20, X0, S_ys, max_out=512, mode=0, seed=1)
        print(f"  Step 1 (d=20->21, {time.time()-t1:.2f}s): {st1}, got {len(hits1)}", flush=True)

        # Collect (U22, g22, b0, ps, X22) with p_s==1!
        # Option 1: b0 already in U21
        beam21_with_b0 = []
        beam21_no_b0 = []
        for sc, a, b, cp in hits1:
            p = apply(U20, a) & apply(U20, b)
            U21 = U20 + [p]
            X1 = {y: [x for x in X0[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
            b0s = find_nontrivial_b0(U21, sv)
            if b0s:
                for b0, ps, cps in b0s:
                    X1p = {y: [x for x in X1[y] if ((cps & x).bit_count() & 1) == 1] for y in S_ys}
                    if all(X1p[y] for y in S_ys):
                        scp = sum(math.log(len(X1p[y])) for y in S_ys)
                        beam21_with_b0.append((scp, U21, [(a, b, p)], b0, ps, X1p))
            beam21_no_b0.append((sc, U21, [(a, b, p)], X1))
        beam21_with_b0.sort(key=lambda t: -t[0])
        beam21_no_b0.sort(key=lambda t: -t[0])
        print(f"  At d=21: {len(beam21_with_b0)} have b0 & p_s==1 (best sc={beam21_with_b0[0][0]:.2f} if any), total U21={len(beam21_no_b0)}" if beam21_with_b0 else f"  At d=21: 0 have b0 & p_s==1, total U21={len(beam21_no_b0)}", flush=True)

        # Step 2 (d=21 -> 22): expand BOTH beam21_with_b0 (keep p_s) AND top 24 beam21_no_b0 (find b0 at d=22)!
        t2s = time.time()
        beam22 = []
        # 2a: from beam21_with_b0 (top 24)
        for scp, U21, g21, b0, ps, X1p in beam21_with_b0[:24]:
            h2, _ = run_guided_step(U21, X1p, S_ys, max_out=64, mode=0, seed=2)
            for sc2, a, b, cp in h2:
                p = apply(U21, a) & apply(U21, b)
                X2p = {y: [x for x in X1p[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                beam22.append((sc2, U21 + [p], g21 + [(a, b, p)], b0, ps, X2p))
        # 2b: from beam21_no_b0 (top 24) -> find b0 at d=22!
        for sc1, U21, g21, X1 in beam21_no_b0[:24]:
            h2, _ = run_guided_step(U21, X1, S_ys, max_out=128, mode=0, seed=2)
            for sc2, a, b, cp in h2:
                p = apply(U21, a) & apply(U21, b)
                U22 = U21 + [p]
                b0s = find_nontrivial_b0(U22, sv)
                if not b0s: continue
                X2 = {y: [x for x in X1[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                for b0, ps, cps in b0s:
                    X2p = {y: [x for x in X2[y] if ((cps & x).bit_count() & 1) == 1] for y in S_ys}
                    if all(X2p[y] for y in S_ys):
                        scp = sum(math.log(len(X2p[y])) for y in S_ys)
                        beam22.append((scp, U22, g21 + [(a, b, p)], b0, ps, X2p))
        beam22.sort(key=lambda t: -t[0])
        if not beam22:
            print(f"  Step 2 (d=21->22, {time.time()-t2s:.2f}s): 0 survivors with b0 & p_s==1!", flush=True); continue
        bl22 = [len(beam22[0][5][y]) for y in S_ys]
        print(f"  Step 2 (d=21->22, {time.time()-t2s:.2f}s): {len(beam22)} survivors with b0 & p_s==1, best sc={beam22[0][0]:.2f}, avg={sum(bl22)/len(S_ys):.2f}", flush=True)

        # Step 3 (d=22 -> 23) EXHAUSTIVE in C!
        t3s = time.time()
        beam23 = []
        for idx22, (sc2, U22, g22, b0, ps, X2p) in enumerate(beam22[:120]):
            h3, _ = run_guided_step(U22, X2p, S_ys, max_out=64, mode=0, seed=3)
            for sc3, a, b, cp in h3:
                p = apply(U22, a) & apply(U22, b)
                X3p = {y: [x for x in X2p[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                beam23.append((sc3, U22 + [p], g22 + [(a, b, p)], b0, ps, X3p))
        beam23.sort(key=lambda t: -t[0])
        if not beam23:
            print(f"  Step 3 (d=22->23, {time.time()-t3s:.2f}s): 0 survivors!", flush=True); continue
        bl23 = [len(beam23[0][5][y]) for y in S_ys]
        print(f"  Step 3 (d=22->23, {time.time()-t3s:.2f}s): {len(beam23)} survivors!! best sc={beam23[0][0]:.2f}, avg={sum(bl23)/len(S_ys):.2f}", flush=True)

        # First quick check: can ANY top U23 extend directly to U30 (M=47)?
        for idx23, (sc3, U23, g23, b0, ps, X3p) in enumerate(beam23[:64]):
            U30, g30 = try_extend_to_T7(U23, g23, sv)
            if U30 is not None:
                print(f"  *** DIRECT U23->U30 HIT at idx23={idx23}!! ***", flush=True)
                res = try_emit(U30, g30, X3p, sv, sw, b0, ps, S_ys)
                if res is not None: return res

        # Step 4 (d=23 -> 24) EXHAUSTIVE in C! (~0.06s each!)
        t4s = time.time()
        beam24 = []
        for idx23, (sc3, U23, g23, b0, ps, X3p) in enumerate(beam23[:200]):
            h4, _ = run_guided_step(U23, X3p, S_ys, max_out=32, mode=0, seed=4)
            for sc4, a, b, cp in h4:
                p = apply(U23, a) & apply(U23, b)
                X4p = {y: [x for x in X3p[y] if ((cp & x).bit_count() & 1) == 0] for y in S_ys}
                beam24.append((sc4, U23 + [p], g23 + [(a, b, p)], b0, ps, X4p))
        beam24.sort(key=lambda t: -t[0])
        print(f"  Step 4 (d=23->24, {time.time()-t4s:.2f}s): {len(beam24)} survivors!!", flush=True)
        for idx24, (sc4, U24, g24, b0, ps, X4p) in enumerate(beam24[:64]):
            U31, g31 = try_extend_to_T7(U24, g24, sv)
            if U31 is not None:
                print(f"  *** U24->U31 HIT at idx24={idx24}!! ***", flush=True)
                res = try_emit(U31, g31, X4p, sv, sw, b0, ps, S_ys)
                if res is not None: return res
    print(f"Bank {k}: finished S_cands without hit.")
    return None

if __name__ == '__main__':
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    solve_bank_fast(k)
