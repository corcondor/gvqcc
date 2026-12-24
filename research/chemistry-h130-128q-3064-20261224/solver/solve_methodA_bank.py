"""Fast 12-core Stage 3A (s2all multi-mask pa dropping + patched selmany + tight_joint + cover_isd) + Stern-ISD Stage 3B solver for Method A H130 (214 paid @ 128Q)."""
import json, random, sys, os, time, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

REPO = Path(r"C:\Users\81808\.openclaw\gvqcc\research\gvqcc_repo_3122")
H130 = REPO / "research/chemistry-dual-phase-20261224/research_h130"
SOL = REPO / "research/chemistry-dual-phase-20261224/solver"
SCR = Path(r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch")
WORK = SCR / "h130_methodA"
os.environ["ANGLE_PARENT"] = r"C:\Users\81808\.openclaw\gvqcc\research\candidate_3068_base"
sys.path.insert(0, str(H130))
sys.path.insert(0, str(SOL))
from check import apply, add, red, bs, complete, rank, orth, ids

BANK = int(sys.argv[1])
FRESH = "--fresh" in sys.argv
t0 = time.time()
def log(*a): print(f"[H130-B{BANK} {time.time()-t0:6.1f}s]", *a, flush=True)
def ws(t): return ' '.join(f'{(t >> (64 * i)) & ((1 << 64) - 1):x}' for i in range(4))
def parity(x): return x.bit_count() & 1

slen, nr = 126, 233
ff = (1 << slen) - 1
full_mask = (1 << nr) - 1

plan_path = WORK / f"plan{BANK}_pa_work.json"
pa_path = WORK / f"pa{BANK}_pa_work.json"

if FRESH or not plan_path.exists() or not pa_path.exists():
    d = json.loads((H130 / f"plan{BANK}.json").read_text())
    d["prefix_stage3"] = [list(x) for x in d["prefix_stage3"][:1]]
    pa = {int(k): v for k, v in json.loads((WORK / f"pa{BANK}_pre1.json").read_text()).items()}
    plan_path.write_text(json.dumps(d))
    pa_path.write_text(json.dumps({str(k): v for k, v in pa.items()}))
else:
    d = json.loads(plan_path.read_text())
    pa = {int(k): v for k, v in json.loads(pa_path.read_text()).items()}

rows = [{int(k): int(v) for k, v in g.items()} for g in d["rows"]]
GG_map = {}
for i, v in enumerate(rows[slen:], slen):
    GG_map.setdefault(v[0] & ~112, []).append(i)
GG = sorted([sum(1 << i for i in v) for v in GG_map.values()], key=lambda x: -x.bit_count())
def diff(x): return sum(h & (x ^ -bool(x & h & -h)) for h in GG)

def setup(A, T):
    B = {}; J = []; K = []
    for t in A:
        r, m = add(B, diff(t), t)
        if r: J.append(t)
        else: K.append(m)
    assert len(K) + len(J) == len(A)
    BA = bs(A)
    V = [v for v in T if add(BA, v)[0]]
    return J, K, V

def exact_class(ax, bx, z, mask, K, rng):
    def split(w, m, ref):
        B = {}; U = []
        for t in K:
            r, v = add(B, t & m, t)
            if not r: U.append(v)
        r, v = red(B, (w ^ ref) & m)
        if r: return None
        return w ^ v, U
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
    (a, X), (b, Y), (c, Z) = L
    return a, b, c, X, Y, Z, free, patch, patch_b, co

def run_tight_one(args):
    ix, sc, wm, t_tup, mask, A_snap, T_snap, pa_snap, seed = args
    a, b, c, X, Y, Z, F, M_p, B_p, C_p = t_tup
    R = [x & mask for x in A_snap]; Q = [x & mask for x in T_snap]
    inp = f"{len(X)} {len(Y)} {len(Z)} {len(R)} {seed + ix}\n" + "\n".join(map(ws, [a, b, c, F, M_p, B_p, C_p] + X + Y + Z + R)) + "\n"
    try:
        p = subprocess.run([str(WORK / "tight_joint.exe")], input=inp, capture_output=True, text=True, timeout=6)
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
    H_126 = vc & ff
    pn = {r: [m for m in h if parity(H_126 & (m ^ h[0])) == ((act ^ vc) >> r) & 1] for r, h in pa_snap.items()}
    if not all(pn.values()): return None
    return va, vb, pn

def run_cover_isd(U_cur, T_cur, A_cur, seed, tries=40000):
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
    for r in range(slen, nr):
        h = pa_cur[r]
        if len(h) <= 1:
            D_r[r] = []
        else:
            B = {}; basis = []
            h0 = h[0]
            for m in h[1:]:
                dm = m ^ h0
                if add(B, dm)[0]: basis.append(dm)
            D_r[r] = basis[:24]
    m_dim = max((len(v) for v in D_r.values()), default=0)
    return D_r, m_dim

def launch_selmany(A, T, pa_cur, seed, base_mask, cap=0):
    J, K, V = setup(A, T)
    D_r, m_dim = build_pa_diffs(pa_cur)
    def f(t): return ' '.join(ws(t >> slen).split()[:2])
    def f107(t): return f'{t & ((1 << 64) - 1):x} {t >> 64:x}'
    inp = [f'{len(V)} {len(J)} {len(GG)} {m_dim} {cap} {nr - slen}']
    for t in J + GG: inp.append(f(t))
    for v_vec in V:
        inp.append(f(v_vec))
        vf = v_vec & ff
        for l in range(m_dim):
            mask_l = 0
            for r in range(slen, nr):
                dr = D_r[r]
                if l < len(dr) and parity(vf & dr[l]):
                    mask_l |= 1 << (r - slen)
            inp.append(f107(mask_l))
    inp.append(str(seed))
    inp.append(str(base_mask))
    p = subprocess.run([str(WORK / "selmany.exe")], input='\n'.join(inp) + '\n', capture_output=True, text=True)
    if p.returncode != 0: return []
    seen = set(); out = []
    for ln in p.stdout.splitlines():
        toks = ln.split()
        if len(toks) < 6: continue
        w_m, h_s, a_s, b_s, c_s, r_s = toks[:6]
        key = (h_s, a_s, b_s, c_s)
        if key in seen: continue
        seen.add(key)
        out.append((int(w_m), int(h_s, 16), a_s, b_s, c_s, int(r_s)))
    out.sort(key=lambda t: t[-1])
    return out

# ============ STAGE 3A: GROW U -> 92 ============
U_base = d["U81_199"] + [d["p2_199"], d["p3_199"]]
order = d["ord_full"]
H_cur = list(d["H_199"]); hu_cur = list(d["hu_199"]); hv_cur = list(d["hv_199"]); cH_cur = list(d["coeff_H_199"])
T = complete(U_base, [w for i in order[:35] for w in (hu_cur[i], hv_cur[i])])
assert len(T) == 92
pre_pairs = [list(x) for x in d["prefix_stage3"]]
U = list(U_base) + [a & b for a, b in pre_pairs]

# Verify pa invariant on U and H_cur
for r in range(slen, nr):
    m0 = sum((H_cur[i] >> r & 1) << i for i in range(slen))
    assert pa[r][0] == m0, f"pa[{r}][0] mismatch!"
    for m in pa[r][1:]:
        dm = m ^ m0
        assert all(parity((u & ff) & dm) == 0 for u in U), f"pa[{r}] not orthogonal to U!"

multi0 = sum(len(v) > 1 for v in pa.values())
totm0 = sum(len(v) for v in pa.values())
log(f"Stage 3A starting at len(U)={len(U)}/{len(T)} (multi={multi0}/107, tot_masks={totm0})...")

p2, p3 = d["p2_199"], d["p3_199"]
history = [] # stack for backtracking: (U, pre_pairs, H_cur, hu_cur, hv_cur, cH_cur, T, pa)
retry_bt = 0

while len(U) < len(T):
    ts = time.time()
    multi = sum(len(v) > 1 for v in pa.values())
    totm = sum(len(v) for v in pa.values())
    hit = None; hit_src = ""
    if len(U) >= 87:
        for off in range(2):
            res_c = run_cover_isd(U, T, U, 900001 + BANK * 10000 + len(U) * 131 + off * 97 + retry_bt * 313, 15000)
            if res_c:
                va, vb = res_c
                # Check pa preservation for cover_isd hit (exact on all 233 rows!)
                act = va & vb; H_126 = act & ff
                pn = {r: [m for m in h if parity(H_126 & (m ^ h[0])) == 0] for r, h in pa.items()}
                if all(pn.values()):
                    hit = (va, vb, pn); hit_src = "cover_isd"; break
    if hit is None:
        J, K, V = setup(U, T)
        J_bs = bs([diff(x) for x in J])
        bases = [0]
        pre_prods = [a & bv for a, bv in pre_pairs]
        cands_ctrl = ([p2 ^ pre_prods[0]] if pre_prods else []) + [p3] + pre_prods
        for tc in cands_ctrl:
            dt = diff(tc)
            if dt and sum(bool(g & dt) for g in GG) <= 22:
                rr, mm = red(J_bs, dt)
                if not rr and mm and mm not in bases: bases.append(mm)
        for rnd_i in range(6):
            sd = 314159 + BANK * 77771 + len(U) * 1009 + rnd_i * 93217 + retry_bt * 55555
            rng_c = random.Random(sd)
            S = []
            cap_try = 0
            for bi, bm in enumerate(bases[:8]):
                L_res = launch_selmany(U, T, pa, sd + bi * 31, bm, cap=cap_try)
                S.extend(L_res[:120])
            dedup = {}
            for item in S:
                key = item[1:5]
                if key not in dedup or item[5] < dedup[key][5]: dedup[key] = item
            # Keep lowest-cost classes + moderate-wm classes (preserve pa multi-mask freedom!)
            all_vals = list(dedup.values())
            if multi >= 20:
                by_cost = sorted(all_vals, key=lambda x: (x[5], x[0]))[:100]
                gentle = sorted([x for x in all_vals if x[5] <= 70], key=lambda x: (x[0], x[5]))[:120]
                seen_k = set(); X_top = []
                for x in gentle + by_cost:
                    k = x[1:5]
                    if k not in seen_k: seen_k.add(k); X_top.append(x)
                X_top = X_top[:220]
            else:
                X_top = sorted(all_vals, key=lambda x: (x[5], x[0]))[:220]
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
                for u0, v0, w0 in sym_list:
                    t_tup = exact_class(u0 & mask, v0 & mask, w0 & mask, mask, Kp, rng_c)
                    if t_tup:
                        a0, b0, c0, X0, Y0, Z0, F0, M0, B0, C0 = t_tup
                        sc = len(X0) + len(Y0) + len(Z0) - (F0.bit_count() + M0.bit_count() + B0.bit_count() + C0.bit_count())
                        ka = len(X0) - M0.bit_count(); kb = len(Y0) - B0.bit_count(); kc = len(Z0)
                        if sc >= 2 and multi >= 15:
                            # Prefer solvable sc with gentler pa consumption!
                            val = min(sc, 10) * 1.5 - 0.12 * wm_real - 0.08 * abs(ka - 42) - 0.08 * abs(kb - 42) - 0.08 * abs(kc - 45)
                        else:
                            val = sc - 0.12 * abs(ka - 42) - 0.10 * abs(kb - 42) - 0.11 * abs(kc - 45)
                        pats.append((val, sc, wm_real, t_tup, mask))
            pats.sort(key=lambda z: -z[0])
            if rnd_i == 0:
                log(f"  step {len(U)}->92 (|J|={len(J)}, |K|={len(K)}, |V|={len(V)}, multi={multi}, totm={totm}): {len(X_top)} classes -> {len(pats)} pats" + (f", top sc={pats[0][1]} wm={pats[0][2]}" if pats else ""))
            if not pats: continue
            args_list = [(ix, sc, wm_r, t_tup, mask_r, list(U), list(T), pa, sd * 100) for ix, (_, sc, wm_r, t_tup, mask_r) in enumerate(pats[:300])]
            with ThreadPoolExecutor(max_workers=12) as ex:
                futs = [ex.submit(run_tight_one, ag) for ag in args_list]
                for fut in as_completed(futs):
                    res = fut.result()
                    if res is not None:
                        hit = res; hit_src = f"tight_joint(rnd={rnd_i})"
                        ex.shutdown(wait=False, cancel_futures=True); break
            if hit: break
    if hit is None and len(U) >= 76:
        res_c = run_cover_isd(U, T, U, 555001 + BANK * 1000 + len(U) * 31 + retry_bt * 97, 80000)
        if res_c:
            va, vb = res_c; act = va & vb; H_126 = act & ff
            pn = {r: [m for m in h if parity(H_126 & (m ^ h[0])) == 0] for r, h in pa.items()}
            if all(pn.values()):
                hit = (va, vb, pn); hit_src = "cover_isd_fallback"
    if hit is None:
        if history and retry_bt < 12:
            retry_bt += 1
            log(f"  Stalled at len(U)={len(U)}/92 (multi={multi}) -> BACKTRACKING 1 step (retry_bt={retry_bt})!")
            U, pre_pairs, H_cur, hu_cur, hv_cur, cH_cur, T, pa = history.pop()
            continue
        raise RuntimeError(f"Bank {BANK} Stage 3A stalled at len(U)={len(U)}/92!")
    # Save snapshot for backtracking
    history.append((list(U), [list(x) for x in pre_pairs], list(H_cur), list(hu_cur), list(hv_cur), list(cH_cur), list(T), {k: list(v) for k, v in pa.items()}))
    va, vb, pn = hit
    changed = {r: pn[r][0] ^ pa[r][0] for r in range(slen, nr) if pn[r][0] != pa[r][0]}
    if changed:
        def patch_vec(w):
            wf = w & ff
            for r, dm in changed.items():
                if parity(wf & dm): w ^= 1 << r
            return w
        assert all(patch_vec(u) == u for u in U)
        H_cur = [patch_vec(w) for w in H_cur]
        hu_cur = [patch_vec(w) for w in hu_cur]
        hv_cur = [patch_vec(w) for w in hv_cur]
        cH_cur = [patch_vec(w) for w in cH_cur]
        T = [patch_vec(w) for w in T]
    act = va & vb
    assert not red(bs(U), va)[0] and not red(bs(U), vb)[0]
    assert red(bs(U), act)[0] and not red(bs(T), act)[0]
    U.append(act); pre_pairs.append([va, vb]); pa = pn
    d["H_199"] = H_cur; d["hu_199"] = hu_cur; d["hv_199"] = hv_cur; d["coeff_H_199"] = cH_cur
    d["prefix_stage3"] = pre_pairs
    plan_path.write_text(json.dumps(d))
    pa_path.write_text(json.dumps({str(k): v for k, v in pa.items()}))
    nm_a = sum(len(v) > 1 for v in pa.values())
    log(f"  Stage3A len(U)={len(U)}/92 ({time.time()-ts:.2f}s) {hit_src} changed={len(changed)} multi->{nm_a}")

log("Stage 3A 92/92 COMPLETE!! Now running Stern-ISD Stage 3B (38 cuts)...")
from rebuild import preparekill, redx, word, addresses, M, N
def intersect(X, Y, n): return orth(orth(X, n) + orth(Y, n), n)
def lift(v): return sum(1 << a for i in ids(v) for a in rows[i].values())
H = H_cur; gates = d["gates"]
p1_v, p2_v, p3_v = d["p1_199"], d["p2_199"], d["p3_199"]
x_l, y_l, z_l = addresses[4], addresses[5] ^ lift(p2_v), addresses[6] ^ lift(p3_v)
L_low = [x_l, y_l, z_l, x_l & y_l, x_l & z_l, y_l & z_l, x_l & y_l & z_l]
sels = []
for lo in range(1, 8):
    sel = M
    for j, vv in enumerate(L_low[:3]): sel &= vv if lo >> j & 1 else M ^ vv
    sels.append(sel)
A_mix = [lift(hu_cur[i]) ^ apply(sels, u0) for i, (u0, v0, m) in enumerate(gates)]
B_mix = [lift(hv_cur[i]) ^ apply(sels, v0) for i, (u0, v0, m) in enumerate(gates)]
G_137 = list(map(lift, H)) + L_low
bg = bs(G_137)
def coord(v): return redx(bg, v)
def high(V): return [apply(H, m) for m in intersect(V, [1 << i for i in range(130)], 137)]
target_w, before_w = word(BANK), word(BANK - 1)
fixed_14 = [M] + addresses[:4] + addresses[7:] + [target_w[i] ^ target_w[i - 1] for i in range(6, 35, 7)]
f_c = list(map(coord, fixed_14 + addresses[4:7]))
ab_c = [(coord(a), coord(b)) for a, b in zip(A_mix, B_mix)]
Q = complete(f_c, [coord(t) for t in L_low[3:]] + [coord(lift(t)) for t in T])
attained = list(T); stream = []
for pos, i in enumerate(order):
    following = complete(Q, list(ab_c[i]))
    inc = len(following) - len(Q)
    if inc:
        U0, T0 = high(Q), high(following)
        cur_U = list(U0); cur_att = list(attained)
        while len(cur_U) < len(T0):
            hit_s = None
            for off in range(25):
                hit_s = run_cover_isd(cur_U, T0, cur_att, 777001 + BANK * 10000 + pos * 997 + len(cur_U) * 31 + off * 131, 40000)
                if hit_s: break
            assert hit_s is not None, f"Stream ISD failed at pos={pos}"
            a_s, b_s = hit_s; p_s = a_s & b_s
            stream.append([a_s, b_s]); cur_U.append(p_s); cur_att.append(p_s)
        attained = complete(attained, T0)
    Q = following
    if 35 <= pos + 1 <= 54:
        need = f_c + [w for j in order[pos + 1:] for w in ab_c[j]]
        keep = complete(f_c, intersect(Q, need, 137))
        if len(keep) < len(Q): Q = keep
assert len(stream) == 38 and len(attained) == 130
log(f"Stage 3B 38/38 COMPLETE!! Emitting Bank {BANK} H130 (214 paid @ 128Q) KMB...")

U_199 = d["U81_199"]
d_out = dict(d)
d_out["U144_gates"] = [[a, b, U_199[14 + i]] for i, (a, b) in enumerate(d["U144_gates"])]
d_out["stage3"] = pre_pairs
d_out["stream"] = stream
d_out["partial_controls"] = []
d_out["p1_is_a10"] = True
d_out["keep_p1"] = True
d_out["retire_p1_in_stream"] = True
d_out["protect"] = []
d_out["p1_mask"] = 0
replay_p = WORK / f"angle_k_{BANK}_h130_replay.json"
replay_p.write_text(json.dumps(d_out))
out_kmb = WORK / f"angle_k_{BANK}.kmb"
env = os.environ.copy(); env["PYTHONPATH"] = str(SOL)
subprocess.run([sys.executable, "-u", str(WORK / "emit_h130_methodA.py"), str(BANK), str(replay_p), str(out_kmb)], env=env, check=True)
log(f"*** VICTORY BANK {BANK} H130 = 214 PAID @ 128Q: {out_kmb} ***")
