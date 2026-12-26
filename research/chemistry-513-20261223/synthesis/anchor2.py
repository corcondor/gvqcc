"""Adapt the 2-link search in PR699 to 136 rows and 32.5 pairs."""
from f65 import *
t_dom = time.time()
BH136 = {}
for v in H_136: add(BH136, v, 0)
cols_rem = list(fix17_g) + [v for g in rem_gates for v in (um_g[g], vm_g[g])]
M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))

canon0 = build_rref(fix14_136)
M6 = [[apply(piP, fix14_136[i] & fix14_136[j]) for j in range(14)] for i in range(14)]
tbl0 = {}
for am_hi in range(1, 1 << 13):
    am = am_hi << 1
    av = apply(fix14_136, am)
    cols = [0] * 14
    for i in ids(am):
        mi = M6[i]
        for j in range(14): cols[j] ^= mi[j]
    B6 = {}; ker = []
    for j in range(1, 14):
        r, cm = red(B6, cols[j], 1 << j, add=True)
        if r == 0: ker.append(cm)
    if not ker: continue
    nk = len(ker)
    k_vals = [apply(fix14_136, km) for km in ker]
    cur_bm = 0; cur_bv = 0
    for step in range(1, 1 << nk):
        lsb = (step & -step).bit_length() - 1
        cur_bm ^= ker[lsb]; cur_bv ^= k_vals[lsb]
        if cur_bm <= am: continue
        c = canon0(av & cur_bv)
        if c and c not in tbl0: tbl0[c] = (am, cur_bm)
pool0 = list(tbl0.keys())
print(f"EXHAUSTIVE tbl0 size = {len(pool0)} ({time.time()-t_dom:.2f}s)", flush=True)

def solve2_Q0(target_136):
    tc = canon0(target_136)
    if tc == 0: return []
    if tc in tbl0: return [tbl0[tc]]
    for c in pool0:
        if (c ^ tc) in tbl0: return [tbl0[c], tbl0[c ^ tc]]
    return None

def find_links(base_136, cur_gs, n_iters=240, top_k=80, only_last_and_fix14=False):
    prods_136 = []; Bp = bs(base_136)
    if only_last_and_fix14 and len(base_136) > 14:
        for i in range(14):
            for j in range(i):
                vp = base_136[i] & base_136[j]
                if red(Bp, vp)[0]: add(Bp, vp); prods_136.append(vp)
        last_v = base_136[-1]
        for j in range(1, 14):
            vp = last_v & base_136[j]
            if red(Bp, vp)[0]: add(Bp, vp); prods_136.append(vp)
    else:
        for i in range(len(base_136)):
            for j in range(i):
                vp = base_136[i] & base_136[j]
                if red(Bp, vp)[0]: add(Bp, vp); prods_136.append(vp)
    B_t = dict(BH136); Q_136 = []; B_cur = bs(base_136)
    for idx, vp in enumerate(prods_136):
        r, cm = red(B_t, vp, 1 << idx, add=True)
        if r == 0:
            vh = apply(prods_136, cm)
            if red(B_cur, vh)[0]: add(B_cur, vh); Q_136.append(vh)
    Q_f8 = [v & M132 for v in Q_136]
    B_both = {}; deps = []
    for idx, v in enumerate(cols_rem):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vf in enumerate(Q_f8):
        r, cm = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
        if r == 0: deps.append(cm)
    outside_idx = [i for i, g in enumerate(rem_gates) if g not in cur_gs]
    inside_idx = [i for i, g in enumerate(rem_gates) if g in cur_gs]
    out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
    def out_gw(cm):
        m = (cm & out_mask) >> 17
        return ((m | (m >> 1)) & M_EV).bit_count()
    rng2 = random.Random(101 + BANK + len(base_136)); best_add = 99; best_cands = {}
    for it in range(n_iters):
        p1 = list(outside_idx); rng2.shuffle(p1); p2 = list(inside_idx); rng2.shuffle(p2)
        arr = deps[:]; piv = 0
        for gi in p1 + p2:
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
                aw = out_gw(vi)
                if aw <= best_add + 4: best_cands[vi >> len(cols_rem)] = (aw, vi)
                if aw < best_add: best_add = aw
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_rem)) == 0: continue
                aw = out_gw(vij)
                if aw <= best_add + 4: best_cands[vij >> len(cols_rem)] = (aw, vij)
                if aw < best_add: best_add = aw
    out = []
    for aw, cm in sorted(best_cands.values(), key=lambda x: x[0])[:top_k]:
        qm = cm >> len(cols_rem)
        v136 = apply(Q_136, qm)
        gs = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
        out.append((aw, v136, gs))
    return out

U_base = list(fix14_136); G_base = []
def add_u_gate(a_mask, b_mask):
    vp = apply(U_base, a_mask) & apply(U_base, b_mask)
    assert apply(piP, vp) == 0
    rem, cm = red(bs(U_base), vp)
    if rem == 0: return cm
    idx = len(U_base)
    U_base.append(vp); G_base.append((a_mask, b_mask, vp))
    return 1 << idx

def express_in(basis_list, vec):
    r, cm = red(bs(basis_list), vec)
    assert r == 0
    return cm

B_Q0full = {}
for v in fix14_136 + [fix14_136[i] & fix14_136[j] for i in range(14) for j in range(i)]:
    add(B_Q0full, v, 0)

def absorb_chain_link(v_prev, target_v):
    B_pv = dict(B_Q0full)
    for i in range(1, 14): add(B_pv, v_prev & fix14_136[i], 1 << i)
    r2, a_mask = red(B_pv, target_v)
    if r2 != 0: return None
    if a_mask == 0:
        dec = solve2_Q0(target_v)
        return ([], dec) if dec is not None else None
    av = apply(fix14_136, a_mask)
    syn = apply(piP, v_prev & av)
    B6 = {}
    for j in range(14): add(B6, apply(piP, fix14_136[j] & av), 1 << j)
    r6, b_mask = red(B6, syn)
    if r6 != 0: return None
    g_pv = (v_prev ^ apply(fix14_136, b_mask)) & av
    rem_q0 = target_v ^ g_pv
    if red(B_Q0full, rem_q0)[0] != 0 or apply(piP, rem_q0) != 0: return None
    dec = solve2_Q0(rem_q0)
    if dec is None: return None
    return ([(b_mask, a_mask, g_pv)], dec)

# Beam search (width 2) over linear combos of v_chain -> 11-gate U_25 with |t0123| <= 37!!
c0 = find_links(fix14_136, set(), 240, 100)
v0_cands = []
for aw, v, gs in c0:
    dec = solve2_Q0(v)
    if dec is None: continue
    cand_vs = [apply(fix14_136, am) & apply(fix14_136, bm) for am, bm in dec]
    if rank(fix14_136 + cand_vs + E1_136) != rank(fix14_136 + cand_vs) + 30: continue
    Ub = list(fix14_136); Gb = []
    for am, bm in dec:
        vp = apply(Ub, am) & apply(Ub, bm)
        if red(bs(Ub), vp)[0]: Ub.append(vp); Gb.append((am, bm, vp))
    v0_cands.append((len(gs), Ub, Gb, [v], [express_in(Ub, v)], set(gs)))
    if len(v0_cands) >= 2: break
assert v0_cands
print(f"Link 0 beam: sizes={[x[0] for x in v0_cands]}, len(U)={[len(x[1]) for x in v0_cands]} ({time.time()-t_dom:.2f}s)", flush=True)

beam = v0_cands
for link_idx in range(1, 2):
    nxt = []
    for sz, Ub, Gb, vc, umc, cur_t in beam:
        best_br = None
        for cm in range(1, 1 << len(vc)):
            v_comb = apply(vc, cm); um_comb = apply(umc, cm)
            # Products of fix14 x fix14 and v_comb x fix14
            prods_136 = []; Bp = bs(fix14_136 + vc)
            for i in range(14):
                for j in range(i):
                    vp = fix14_136[i] & fix14_136[j]
                    if red(Bp, vp)[0]: add(Bp, vp); prods_136.append(vp)
            for j in range(1, 14):
                vp = v_comb & fix14_136[j]
                if red(Bp, vp)[0]: add(Bp, vp); prods_136.append(vp)
            B_t = dict(BH136); Q_136 = []; B_cur = bs(fix14_136 + vc)
            for idx, vp in enumerate(prods_136):
                r, cmq = red(B_t, vp, 1 << idx, add=True)
                if r == 0:
                    vh = apply(prods_136, cmq)
                    if red(B_cur, vh)[0]: add(B_cur, vh); Q_136.append(vh)
            Q_f8 = [v & M132 for v in Q_136]
            B_both = {}; deps = []
            for idx, v in enumerate(cols_rem):
                r, cmq = red(B_both, v, 1 << idx, add=True)
                if r == 0: deps.append(cmq)
            for qi, vf in enumerate(Q_f8):
                r, cmq = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
                if r == 0: deps.append(cmq)
            outside_idx = [i for i, g in enumerate(rem_gates) if g not in cur_t]
            inside_idx = [i for i, g in enumerate(rem_gates) if g in cur_t]
            out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
            rng2 = random.Random(42 + BANK + 13 * link_idx + cm); best_add = 99; best_c = {}
            for it in range(130):
                p1s = list(outside_idx); rng2.shuffle(p1s); p2s = list(inside_idx); rng2.shuffle(p2s)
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
                        m = (vi & out_mask) >> 17; aw = ((m | (m >> 1)) & M_EV).bit_count()
                        if aw <= best_add + 3: best_c[vi >> len(cols_rem)] = (aw, vi)
                        if aw < best_add: best_add = aw
                    for j in range(i + 1, len(arr)):
                        vij = vi ^ arr[j]
                        if (vij >> len(cols_rem)) == 0: continue
                        m = (vij & out_mask) >> 17; aw = ((m | (m >> 1)) & M_EV).bit_count()
                        if aw <= best_add + 3: best_c[vij >> len(cols_rem)] = (aw, vij)
                        if aw < best_add: best_add = aw
            for aw, cmq in sorted(best_c.values(), key=lambda x: x[0])[:60]:
                gsl = {rem_gates[b >> 1] for b in ids((cmq >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
                nt = cur_t | gsl
                if best_br is not None and len(nt) >= best_br[0]: break
                vl = apply(Q_136, cmq >> len(cols_rem))
                res = absorb_chain_link(v_comb, vl)
                if res is None: continue
                gp_list, dec = res
                cand_vs = [x[2] for x in gp_list] + [apply(fix14_136, am) & apply(fix14_136, bm) for am, bm in dec]
                if rank(Ub + cand_vs + E1_136) != rank(Ub + cand_vs) + 30: continue
                if rank(Ub + cand_vs + first_vecs_136) > 88: continue
                if len(orth([(v & M132) for v in (Ub + cand_vs)] + hu_f8, n_f8)) < 11: continue
                Ub2 = list(Ub); Gb2 = list(Gb)
                for bm, am, _ in gp_list:
                    vp = apply(Ub2, um_comb ^ bm) & apply(Ub2, am)
                    if red(bs(Ub2), vp)[0]: Ub2.append(vp); Gb2.append((um_comb ^ bm, am, vp))
                for am, bm in dec:
                    vp = apply(Ub2, am) & apply(Ub2, bm)
                    if red(bs(Ub2), vp)[0]: Ub2.append(vp); Gb2.append((am, bm, vp))
                best_br = (len(nt), Ub2, Gb2, vc + [vl], umc + [express_in(Ub2, vl)], nt)
                break
        if best_br is not None: nxt.append(best_br)
    nxt.sort(key=lambda x: x[0])
    assert nxt, f"Failed beam at Link {link_idx}!"
    beam = nxt[:2]
    print(f"Link {link_idx} beam: sizes={[x[0] for x in beam]}, len(U)={[len(x[1]) for x in beam]} ({time.time()-t_dom:.2f}s)!!", flush=True)


u,g,v,m,t=min(beam,key=lambda z:(z[0]))[1:]
log('chain',len(u),len(t),rank(u+first_vecs_136),len(orth([x&M132 for x in u]+hu_f8,132)))
(cache/'chain.json').write_text(json.dumps([u,g,v,m,sorted(t)]))
