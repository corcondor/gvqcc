from inner import *
from pathlib import Path
import os,sys,subprocess,json,time,itertools,random
from concurrent.futures import ThreadPoolExecutor
from rebuild import word, addresses, M as M1219, N as N1219, redx, span, bits
import terminal7
os.environ['OMP_NUM_THREADS']='1'
SCR=Path.cwd()
M_WORK=SCR
N_RESTORE=0
MIN_M0=34
N_TAIL_KEEP=38
T0_TARGET=84
T_TARGET=87
workid=int(sys.argv[1]) if len(sys.argv)>1 else 0
WORK=SCR/'research'
WORK.mkdir(exist_ok=True)
t0=time.time()
def log(*a):print(f"{time.time()-t0:.2f}s",*a,flush=True)
def XX(xs):
    r = 0
    for x in xs: r ^= x
    return r
def parity(x): return x.bit_count() & 1
def ws(t): return ' '.join(f'{(t >> (64 * i)) & ((1 << 64) - 1):x}' for i in range(4))
def ws2(t): return f'{t & ((1 << 64) - 1):x} {t >> 64:x}'
M64 = (1 << 64) - 1


from concurrent.futures import as_completed
def complete(A,B):
 C0=bs(A)
 return A+[v for v in B if add(C0,v)[0]]
D_new = json.loads((WORK / "new.json").read_text())
pa_init = {int(k): v for k, v in json.loads((WORK / "pa_init.json").read_text()).items()}
rows = [{int(k): int(v) for k, v in r.items()} for r in D_new['rows']]
nr = D_new['nr']; nf = D_new['n_f8']; dimH = D_new['dimH']
ff = (1 << nf) - 1; full_mask = (1 << nr) - 1
gates = D_new['gates']; coeff_L = D_new['coeff_L']; tms = [g[2] for g in gates]
N_RESTORE = D_new['n_restore']; MIN_M0 = D_new['min_m0']; N_TAIL_KEEP = D_new['n_tail_keep']
first_gates = D_new['first_gates']; tail38 = D_new['tail']
U_nr = D_new['U81_199']; p1_nr = D_new['p1_199']; p2_nr = D_new['p2_199']; p3_nr = D_new['p3_199']
fix14_nr = D_new['fix14_199']
H_cur = D_new['H_199']; hu_cur = D_new['hu_199']; hv_cur = D_new['hv_199']; cH_cur = D_new['coeff_H_199']

wk = word(0)
def lift(v):
    out = 0
    for r in ids(v):
        for a in rows[r].values(): out |= 1 << a
    return out
p1_1219 = lift(p1_nr); p2_1219 = lift(p2_nr); p3_1219 = lift(p3_nr)
fix14_1219 = [lift(v) for v in fix14_nr]
fix17_1219 = fix14_1219 + addresses[4:7]
fix12_1219 = fix17_1219[:9] + fix17_1219[14:]
tags = fix17_1219[9:14]
lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]

omit=D_new["omit"]
def check_zero_paid_tail(hu_c, hv_c, tl38):
    x_l = addresses[4]; y_l = addresses[5] ^ p2_1219; z_l = addresses[6] ^ p3_1219
    L7 = [x_l, y_l, z_l, x_l & y_l, x_l & z_l, y_l & z_l, x_l & y_l & z_l]
    u_m = [lift(hu_c[i]) ^ apply(L7, pt2L7(gates[i][0])) for i in range(94)]
    v_m = [lift(hv_c[i]) ^ apply(L7, pt2L7(gates[i][1])) for i in range(94)]
    L = list(fix12_1219) + [apply(tags,m)for m in orth([omit],5)] + [p2_1219]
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

groups = {}
for r in range(nf, nr):
    sig = tuple((u >> r) & 1 for u in U_nr)
    groups.setdefault(sig, 0); groups[sig] |= 1 << r
GG = list(groups.values())
def diff(v):
    out = 0
    for g in GG:
        f0 = g & -g
        out |= g & (v ^ -bool(v & f0))
    return out

xsol = {r: sum(((H_cur[i] >> r) & 1) << i for i in range(nf)) for r in range(nf, nr)}
pa_s0 = {r: [xsol[r]] + [m for m in pa_init[r] if m != xsol[r]] for r in range(nf, nr)}

U_base = list(U_nr) + [p2_nr, p3_nr]
T_init = list(U_base)
BT = bs(T_init)
for i in first_gates:
    for v in (hu_cur[i], hv_cur[i]):
        if add(BT, v)[0]: T_init.append(v)

assert len(T_init) == 87

# ============ KxK BOOST v3 ============
kxk_v3_file=WORK/'kxk_v3_state.json'
assert kxk_v3_file.exists()
if kxk_v3_file.exists():
    st_k = json.loads(kxk_v3_file.read_text())
    U = st_k["U"]; pre_pairs = st_k["pre_pairs"]; H_cur = st_k["H_cur"]
    hu_cur = st_k["hu_cur"]; hv_cur = st_k["hv_cur"]; cH_cur = st_k["cH_cur"]; T = st_k["T"]
    pa = {int(k): v for k, v in st_k["pa"].items()}
# ============ PROVEN SELMANY + TIGHT_JOINT STAGE 3A ============
s3a_file = WORK / "stage3a_dynamic.json"
if s3a_file.exists():
    sd_a = json.loads(s3a_file.read_text())
    U = sd_a["U"]; pre_pairs = sd_a["pre_pairs"]; H_cur = sd_a["H_cur"]
    hu_cur = sd_a["hu_cur"]; hv_cur = sd_a["hv_cur"]; cH_cur = sd_a["cH_cur"]; T = sd_a["T"]
else:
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
        free = ff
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
            elif v == u:
                if i == j: patch |= first; patch_b |= first
                else: co |= first; mc |= first
            else:
                ma |= first; mb |= first; mc |= first
                va |= first & -i; vb |= first & -j; vc |= first & -(i & j)
        L = [split(x, m, v) for x, m, v in [(ax, ma, va), (bx, mb, vb), (z, mc, vc)]]
        if not all(L): return None
        (a, X0), (b, Y0), (c, Z0) = L
        return a, b, c, X0, Y0, Z0, free, patch, patch_b, co

    def run_tight_one(args):
        ix, sc, wm, t_tup, mask, A_snap, T_snap, pa_snap, seed = args
        a, b, c, X0, Y0, Z0, F0, M_p, B_p, C_p = t_tup
        R = [x & mask for x in A_snap]; Q = [x & mask for x in T_snap]
        inp = f"{len(X0)} {len(Y0)} {len(Z0)} {len(R)} {seed + ix}\n" + "\n".join(map(ws, [a, b, c, F0, M_p, B_p, C_p] + X0 + Y0 + Z0 + R)) + "\n"
        try:
            p = subprocess.run([str(M_WORK / "tight_joint.exe")], input=inp, capture_output=True, text=True, timeout=4)
        except subprocess.TimeoutExpired:
            return None
        if p.returncode != 0: return None
        vals = [int(z, 16) for z in p.stdout.split()]
        if len(vals) < 8: return None
        x = sum(w << (64 * i) for i, w in enumerate(vals[:4]))
        y = sum(w << (64 * i) for i, w in enumerate(vals[4:8]))
        rB = bs(R); qB = bs(Q)
        if red(qB, x & y)[0]: return None
        va, vb = apply(A_snap, red(rB, x)[1]), apply(A_snap, red(rB, y)[1])
        if red(bs(A_snap), va)[0] or red(bs(A_snap), vb)[0]: return None
        act = va & vb
        if not red(bs(A_snap), act)[0]: return None
        vc = apply(T_snap, red(qB, act & mask)[1])
        H_f = vc & ff
        pn = {r: [m for m in h if parity(H_f & (m ^ h[0])) == ((act ^ vc) >> r) & 1] for r, h in pa_snap.items()}
        if not all(pn.values()): return None
        return va, vb, pn

    def run_cover_isd_s3(U_cur, T_cur, A_cur, seed, tries=15000):
        inp = f"{nr} {len(U_cur)} {len(T_cur)} {len(A_cur)} {seed}\n" + "\n".join(map(ws, U_cur + T_cur + A_cur)) + "\n"
        p = subprocess.run([str(SCR / "cover_isd.exe"), str(tries)], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            a = sum(w << (64 * i) for i, w in enumerate(r[:4]))
            b = sum(w << (64 * i) for i, w in enumerate(r[4:]))
            if (not red(bs(U_cur), a)[0]) and (not red(bs(U_cur), b)[0]) and (not red(bs(T_cur), a & b)[0]) and red(bs(A_cur), a & b)[0]:
                return a, b
        return None

    def build_pa_diffs(pa_cur):
        D_r = {}
        for r in range(nf, nr):
            h = pa_cur[r]
            if len(h) <= 1: D_r[r] = []
            else:
                B = {}; basis = []; h0 = h[0]
                for m in h[1:]:
                    dm = m ^ h0
                    if add(B, dm)[0]: basis.append(dm)
                D_r[r] = basis[:24]
        return D_r, max((len(v) for v in D_r.values()), default=0)

    def launch_selmany(A, T_s, pa_cur, seed, base_mask, cap=0):
        J, K, V = setup(A, T_s)
        D_r, m_dim = build_pa_diffs(pa_cur)
        def f(t): return ' '.join(ws(t >> nf).split()[:2])
        def fsh(t): return f'{t & M64:x} {t >> 64:x}'
        inp = [f'{len(V)} {len(J)} {len(GG)} {m_dim} {cap} {nr - nf}']
        for t in J + GG: inp.append(f(t))
        for v_vec in V:
            inp.append(f(v_vec))
            vf = v_vec & ff
            for l in range(m_dim):
                mask_l = 0
                for r in range(nf, nr):
                    dr = D_r[r]
                    if l < len(dr) and parity(vf & dr[l]): mask_l |= 1 << (r - nf)
                inp.append(fsh(mask_l))
        inp.append(str(seed)); inp.append(str(base_mask))
        p = subprocess.run([str(M_WORK / "broaden")], input='\n'.join(inp) + '\n', capture_output=True, text=True)
        if p.returncode != 0: return []
        seen = set(); out = []
        for ln in p.stdout.splitlines():
            toks = ln.split()
            if len(toks) < 6: continue
            w_m, h_s, a_s, b_s, c_s, r_s = toks[:6]
            key = (h_s, a_s, b_s, c_s)
            if key in seen: continue
            seen.add(key); out.append((int(w_m), int(h_s, 16), a_s, b_s, c_s, int(r_s)))
        out.sort(key=lambda t: t[-1])
        return out

    log(f"Stage 3A (selmany + tight_joint) starting at len(U)={len(U)}/{len(T)}...")
    history = []; retry_bt = 0; bad_acts = set()
    special=[i for i in range(nf,nr)if len(rows[i])==1]
    external=[w&ff for w in D_new['lks_out_nr']]
    while len(U)<len(T):
        # Preserve U and all four external links. Keep a basis of
        # possible changes on T, separately at each singleton.
        constraints=[w&ff for w in U]+external
        seen={}
        freedoms=[]
        for v in orth(constraints,nf):
            col=sum(parity(v&w)<<k for k,w in enumerate(T))
            if add(seen,col)[0]:freedoms.append(v)
        for r in special:
            m=pa[r][0]
            pa[r]=[m]+[m^v for v in freedoms]

        ts = time.time()
        multi = sum(len(v) > 1 for v in pa.values())
        hit = None; hit_src = ""
        if len(U) >= len(T) - 5:
            for off in range(5 if workid==84 else 2):
                res_c = run_cover_isd_s3(U, T, U, (921901 if workid==84 else 910001) + len(U) * 131 + off * 97 + retry_bt * 313, 20000 if workid==84 else 15000)
                if res_c:
                    va, vb = res_c; act = va & vb; H_f = act & ff
                    pn = {r: [m for m in h if parity(H_f & (m ^ h[0])) == 0] for r, h in pa.items()}
                    if all(pn.values()):
                        hit = (va, vb, pn); hit_src = "cover_isd"; break
        if hit is None:
            J, K, V = setup(U, T)
            J_bs = bs([diff(x) for x in J])
            cand_bases = []
            pre_prods = [a & bv for a, bv in pre_pairs]
            for tc in [p2_nr, p3_nr, p2_nr ^ p3_nr] + pre_prods:
                dt = diff(tc)
                ag = sum(bool(g & dt) for g in GG) if dt else 99
                if 0 < ag <= 22:
                    rr, mm = red(J_bs, dt)
                    if not rr and mm: cand_bases.append((ag, mm))
            if len(J) <= 12:
                for mm in range(1, 1 << len(J)):
                    dt = diff(apply(J, mm))
                    ag = sum(bool(g & dt) for g in GG)
                    if 0 < ag <= 18: cand_bases.append((ag, mm))
            cand_bases.sort()
            bases = [0]
            for _, mm in cand_bases:
                if mm not in bases: bases.append(mm)
            bases = bases[:1]
            n_rnds=4
            for rnd_i in range(n_rnds):
                sd = 1054871 + 223 * 777 + len(U) * 1009 + rnd_i * 93217 + retry_bt * 55555
                rng_c = random.Random(sd)
                S = []
                for bi, bm in enumerate(bases[:10]):
                    S.extend(launch_selmany(U, T, pa, sd + bi * 31, bm, cap=0))
                dedup = {}
                for item in S:
                    key = item[1:5]
                    if key not in dedup or item[5] < dedup[key][5]: dedup[key] = item
                all_vals = list(dedup.values())
                sc0_cost = 3 * len(K) - nf
                if multi >= 12:
                    gentle = sorted([x for x in all_vals if x[5] <= sc0_cost + 1 and x[0] <= max(16, multi - 8)], key=lambda x: (x[0], x[5]))[:140]
                    by_cost = sorted(all_vals, key=lambda x: (x[5], x[0]))[:100]
                    seen_k = set(); X_top = []
                    for x in gentle + by_cost:
                        k = x[1:5]
                        if k not in seen_k: seen_k.add(k); X_top.append(x)
                    X_top = X_top[:220]
                else:
                    X_top = sorted(all_vals, key=lambda x: (x[5], rng_c.random()))[:500]
                pats = []
                for wm, j_m, a_s, b_s, z_s, cost in X_top:
                    x = apply(J, int(a_s, 16)); y = apply(J, int(b_s, 16))
                    c = apply(V, j_m) ^ apply(J, int(z_s, 16))
                    cf = c & ff
                    drop_m = sum(1 << r for r, h in pa.items() if len(h) > 1 and any(parity(cf & (m ^ h[0])) for m in h[1:]))
                    mask = full_mask ^ drop_m
                    wm_real = drop_m.bit_count()
                    Kp = [v & mask for v in K]
                    sym_list = [(x, y, c)] if (x == 0 and y == 0) else ([(x, y, c), (y, x, c)] if (x == 0 or y == 0) else [(x, y, c), (y, x, c), (x, y ^ x, c ^ x), (y ^ x, x, c ^ x), (y, y ^ x, c ^ y), (y ^ x, y, c ^ y)])
                    n_ec = 1
                    rng_c.shuffle(sym_list)
                    for u0,v0,w0 in sym_list[:1]:
                        for _ec in range(n_ec):
                            t_tup = exact_class(u0 & mask, v0 & mask, w0 & mask, mask, Kp, rng_c)
                            if t_tup:
                                a0, b0, c0, X0, Y0, Z0, F0, M0, B0, C0 = t_tup
                                sc = len(X0) + len(Y0) + len(Z0) - (F0.bit_count() + M0.bit_count() + B0.bit_count() + C0.bit_count())
                                ka = len(X0) - M0.bit_count(); kb = len(Y0) - B0.bit_count(); kc = len(Z0)
                                bal = 0.06 * abs(ka - 42) + 0.06 * abs(kb - 42) + 0.06 * abs(kc - 45)
                                if sc >= 0:
                                    if multi >= 12 and len(J) <= 6:
                                        val = 50.0 + min(sc, 4) * 1.2 - 1.40 * wm_real - bal
                                    elif multi >= 15:
                                        val = 50.0 + min(sc, 8) * 1.5 - 0.25 * wm_real - bal
                                    else:
                                        val = 50.0 + sc - bal
                                else:
                                    val = sc - 0.35 * wm_real - bal
                                val += rng_c.uniform(-1.5, 1.5)
                                pats.append((val, sc, wm_real, t_tup, mask))
                pats = [p for p in pats if p[1] >= -9]
                pats.sort(key=lambda z: -z[0])
                if rnd_i == 0:
                    log(f"  step {len(U)}->{len(T)} (|J|={len(J)}, |K|={len(K)}, |V|={len(V)}, multi={multi}): {len(X_top)} cls -> {len(pats)} pats(sc>=-9)" + (f", top sc={pats[0][1]} wm={pats[0][2]}" if pats else ""))
                if not pats: continue
                args_list = [(ix, sc, wm_r, t_tup, mask_r, list(U), list(T), pa, sd * 100) for ix, (_, sc, wm_r, t_tup, mask_r) in enumerate(pats[:140])]
                with ThreadPoolExecutor(max_workers=4) as ex:
                    futs = [ex.submit(run_tight_one, ag) for ag in args_list]
                    for fut in as_completed(futs):
                        res = fut.result()
                        if res is not None:
                            if (len(U), res[0] & res[1]) in bad_acts: continue
                            hit = res; hit_src = f"tight_joint(rnd={rnd_i})"
                            ex.shutdown(wait=False, cancel_futures=True); break
                if hit: break
        if hit is None:
            if history and retry_bt < 16:
                retry_bt += 1
                n_pop = 2 if (retry_bt % 3 == 0 and len(history) >= 2) else 1
                log(f"  Stalled at {len(U)}/{len(T)} -> BACKTRACKING {n_pop} step(s) (retry_bt={retry_bt})!")
                for _ in range(n_pop):
                    bad_acts.add((len(U) - 1, U[-1]))
                    U, pre_pairs, H_cur, hu_cur, hv_cur, cH_cur, T, pa = history.pop()
                continue
            raise RuntimeError(f"Stalled at len(U)={len(U)}/{len(T)}!")
        history.append((list(U), [list(x) for x in pre_pairs], list(H_cur), list(hu_cur), list(hv_cur), list(cH_cur), list(T), {k: list(v) for k, v in pa.items()}))
        va, vb, pn = hit
        changed = {r: pn[r][0] ^ pa[r][0] for r in range(nf, nr) if pn[r][0] != pa[r][0]}
        if changed:
            def patch_vec(w):
                wf = w & ff
                for r, dm in changed.items():
                    if parity(wf & dm): w ^= 1 << r
                return w
            assert all(patch_vec(u) == u for u in U)
            H_cur = [patch_vec(w) for w in H_cur]; hu_cur = [patch_vec(w) for w in hu_cur]
            hv_cur = [patch_vec(w) for w in hv_cur]; cH_cur = [patch_vec(w) for w in cH_cur]; T = [patch_vec(w) for w in T]
        act = va & vb
        assert not red(bs(U), va)[0] and not red(bs(U), vb)[0] and red(bs(U), act)[0] and not red(bs(T), act)[0]
        U.append(act); pre_pairs.append([va, vb]); pa = pn
        log(f"  Stage 3A {len(U)}/{len(T)} ({time.time()-ts:.2f}s, {hit_src}, multi={sum(len(v)>1 for v in pa.values())})")

        (WORK/'progress_dynamic.json').write_text(json.dumps(dict(U=U,pre_pairs=pre_pairs,H_cur=H_cur,hu_cur=hu_cur,hv_cur=hv_cur,cH_cur=cH_cur,T=T,pa=pa)))
    free=orth([w&ff for w in U]+external,nf)
    def evaluate(x):
        a,b,c=[sum(parity((w&ff)&x)<<j for j,w in enumerate(V0))for V0 in (hu_cur,hv_cur,cH_cur)]
        return f"{a&M64:x} {a>>64:x} {b&M64:x} {b>>64:x} {c:x}"
    def patch_all(v):
        return [w^XX(parity((w&ff)&v0)<<r for r,v0 in changed.items()) for w in v]
    changed={}
    for r in special:
        rhs=sum(((w>>rows[r][0])&1)<<j for j,w in enumerate([w for i,w in enumerate(wk)if i%7!=6]))
        m=pa[r][0]
        body=[f"{len(free)} 0 1 1",f"{rhs:x} {evaluate(m)}",' '.join(f'{w:x}'for w in tms),*map(evaluate,free)]
        p=subprocess.run([str(SCR/'s2all.exe')],input='\n'.join(body)+'\n',text=True,capture_output=True,check=True)
        assert p.stdout.strip()
        changed[r]=apply(free,int(p.stdout.split()[0],16))
    assert patch_all(U)==U
    H_cur,hu_cur,hv_cur,cH_cur,T=map(patch_all,[H_cur,hu_cur,hv_cur,cH_cur,T])
    s3a_file.write_text(json.dumps({
        "U": U, "pre_pairs": pre_pairs, "H_cur": H_cur,
        "hu_cur": hu_cur, "hv_cur": hv_cur, "cH_cur": cH_cur, "T": T
    }))
    log(f"*** STAGE 3A COMPLETE: len(U)={len(U)}/{len(T)}!! ***")

ok_ep, ep_msg = check_zero_paid_tail(hu_cur, hv_cur, tail38)
log(f"Post-Stage3A zero-paid tail check: {ep_msg}")
assert ok_ep

# ============ STAGE 3B + EMIT 220 PAID @ 128Q KMB!! ============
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
f16g=fix12_g+[apply(tag_g,m)for m in orth([omit],5)]
L7g = [to_g(v) for v in L7]; p1g, p2g, p3g = to_g(p1_1219), to_g(p2_1219), to_g(p3_1219)
low_loc = [sum(1 << a for row in rows for bit, a in row.items() if bit and w >> (bit - 1) & 1) for w in range(128)]
um_g = [to_g(lift(hu_cur[i]) ^ low_loc[gates[i][0]]) for i in range(94)]
vm_g = [to_g(lift(hv_cur[i]) ^ low_loc[gates[i][1]]) for i in range(94)]
controls = lambda gs: [w for i in gs for w in (um_g[i], vm_g[i])]
cut = 94 - N_TAIL_KEEP
mid_g = D_new["ord_full"][MIN_M0:cut]

rng_ord = random.Random(20261224 + 313)
ord_full = None
for z_i in range(60):
    mg = list(mid_g)
    if z_i > 0: rng_ord.shuffle(mg)
    ord_cand = first_gates + mg + list(tail38)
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
    prot_g=[p2g]
    def do_ret_sim(L, rl):
        if len(rl) < N_TAIL_KEEP: return L
        nd = f16g + prot_g + controls(rl)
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
prot_g=[p2g]
def do_ret(L, rl):
    if len(rl) < N_TAIL_KEEP: return L
    nd = f16g + prot_g + controls(rl)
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
            if p.returncode:
                for it in range(50):
                    par=inp.splitlines()
                    par[0]=par[0].rsplit(" ",1)[0]+f" {177000+it}"
                    p=subprocess.run([str(SCR/"cover_isd.exe"),"30000"],input="\n".join(par)+"\n",text=True,capture_output=True)
                    if not p.returncode:break
            assert p.returncode==0,ik
            log("stream",ik,len(A_H))
            r = [int(t, 16) for t in p.stdout.split()]
            vx = sum(w << (64 * i) for i, w in enumerate(r[:4]))
            vy = sum(w << (64 * i) for i, w in enumerate(r[4:]))
            vp = vx & vy
            assert not red(bs(LH_cur), vx)[0] and not red(bs(LH_cur), vy)[0] and red(bs(A_H), vp)[0]
            LG.append(to_g(lift(vp))); A_H.append(vp); stream_pairs.append([vx, vy])
        LG = LG[:before] + [to_g(lift(va)) for va in prescribed]
    LG = do_ret(LG, ord_full[ik + 1:])
assert len(A_H)+1==dimH
LG+=gone
LH_cur=pure_H_of_LG(LG)
Target_H=pure_H_of_LG(complete(LG,f16g+prot_g+controls(ord_full[cut:])))
assert rank(Target_H)==rank(LH_cur)+1
for last in range(1):
    LH_cur=pure_H_of_LG(LG)
    for it in range(50):
        inp=f"{nr} {len(LH_cur)} {len(Target_H)} {len(A_H)} {88000+it}\n"+"\n".join(map(ws,LH_cur+Target_H+A_H))+"\n"
        p=subprocess.run([str(SCR/"cover_isd.exe"),"50000"],input=inp,text=True,capture_output=True)
        if p.returncode==0:break
    assert p.returncode==0
    r=[int(t,16)for t in p.stdout.split()]
    vx=sum(w<<(64*i)for i,w in enumerate(r[:4]));vy=sum(w<<(64*i)for i,w in enumerate(r[4:]))
    assert not red(bs(LH_cur),vx)[0]and not red(bs(LH_cur),vy)[0]and not red(bs(Target_H),vx&vy)[0]and red(bs(A_H),vx&vy)[0]
    stream_pairs.append([vx,vy]);A_H.append(vx&vy)
    
    LG.append(to_g(lift(vx&vy)))
log(f"*** STAGE 3B COMPLETE: {len(stream_pairs)} stream pairs, len(A_H)={len(A_H)}/{dimH}!! ***")

replay_path = WORK / "replay.json"
cert = dict(
    bank=0, rows=rows, nr=nr, n_f8=nf, k_q=0, dimH=dimH, gates=gates, coeff_L=coeff_L,
    hu_199=hu_cur, hv_199=hv_cur, coeff_H_199=cH_cur, H_199=H_cur, U81_199=U_nr, U144_gates=D_new['U144_gates'],
    p1_199=p1_nr, p2_199=p2_nr, p3_199=p3_nr, fix14_199=fix14_nr,
    first_gates=first_gates, min_m0=MIN_M0, p1_mask=0, p1_fix14_mask=0, p1_is_a10=True,
    n_tail_keep=N_TAIL_KEEP, n_restore=N_RESTORE, keep_p1=True, protect=[p2_1219],
    partial_controls=[],omit=omit, ord_full=ord_full, stage3=pre_pairs, stream=stream_pairs
)
replay_path.write_text(json.dumps(cert))
out_kmb = WORK / "angle_k_0.kmb"

subprocess.run([sys.executable,'emit.py',str(replay_path),str(out_kmb)],check=True)
