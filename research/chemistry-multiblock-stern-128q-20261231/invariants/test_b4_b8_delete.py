"""Test actual 1-product deletion via shifted zero-fiber f = t_i + h on ALL 10 light banks of A9G3!
Specifically check:
1. If f = t_i + h (h in {1, a_i, b_i, a_i^b_i, a_i^b_i^1}) is computed FIRST, can a deleted product r != i
   be absorbed by modifying the remaining products on {f = 1}, i.e., (a_k + alpha_k f)(b_k + beta_k f) = t_k + f*(beta_k a_k + alpha_k b_k + alpha_k beta_k)?
2. Note: on Z = {f = 0}, ALL remaining products are unchanged, so a necessary & sufficient condition on Z is:
   t_r |_Z in (H + span{t_k : k != i, r}) |_Z  (actually, if outputs y = h + sum s_k t_k are re-solved,
   then ONLY the output bits where s_r != 0 matter — equivalently, the dependency MUST have coeff 1 on t_r,
   and on Z_bar = {f = 1}, the residual sum_{k in D} t_k + h_Z must lie in span{a_k, b_k, 1} for those k
   whose output mask matches, OR in general: sum_{k != i, r} s'_k * ((a_k + alpha_k f)(b_k + beta_k f)) + s'_i f + h' == y!
"""
import sys, io, zipfile, subprocess, time
import numpy as np
import kickmix as km

t0 = time.perf_counter()
scratch = r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch'
repo = r'C:\Users\81808\.openclaw\gvqcc\research\gvqcc_repo_3122'
raw_zip = subprocess.check_output(['git', '-C', repo, 'show', 'FETCH_HEAD:research/chemistry-prefix-128q-20261230/Chemistry_3013_A9G3_128Q.zip'])
aw0 = np.load(scratch + r'\a9_angle_words.npy')
M1219 = (1 << 1219) - 1

def add_b(B, x, rep=0):
    while x:
        p = x.bit_length()
        if p not in B:
            B[p] = (x, rep)
            return None
        bx, br = B[p]
        x ^= bx; rep ^= br
    return rep

with zipfile.ZipFile(io.BytesIO(raw_zip)) as zf:
    for k in [4, 8, 2, 6, 12, 3, 9, 10, 13, 14]:
        c = km.Circuit.from_file(io.BytesIO(zf.read(f"angle_k_{k}.kmb")), format="kmb")
        lines = str(c).splitlines()
        sel_ids = [q.id for q in c.register_data["selection"]]
        word_ids = [[q.id for q in c.register_data[f"word_{j}"]] for j in range(5)]
        word_id_set = {qid for w in word_ids for qid in w}
        id2out = {}
        out_idx = 0
        for j in range(5):
            for b in range(6):
                id2out[word_ids[j][b]] = out_idx
                out_idx += 1
        state = [0] * c.num_qubits
        for bi, qid in enumerate(sel_ids):
            val = 0
            for ai in range(1219):
                if (ai >> bi) & 1: val |= (1 << ai)
            state[qid] = val
        for j in range(5):
            wcol = aw0[:, 5*(k-1) + j]
            for b in range(7):
                val = 0
                for ai in range(1219):
                    if (int(wcol[ai]) >> b) & 1: val |= (1 << ai)
                state[word_ids[j][b]] = val
        H_list = [M1219] + [state[qid] for qid in sel_ids]
        for j in range(5):
            H_list.append(state[word_ids[j][5]] ^ state[word_ids[j][6]])
        T_list = []  # (a, b, prod, out_bit)
        for ln in lines:
            parts = ln.strip().split()
            if not parts or "if" in parts: continue
            op = parts[0]
            qs = [int(x[1:]) for x in parts[1:] if x.startswith("q")]
            if op == "X": state[qs[0]] ^= M1219
            elif op == "CX": state[qs[1]] ^= state[qs[0]]
            elif op == "CCX":
                prod = state[qs[0]] & state[qs[1]]
                state[qs[2]] ^= prod
                if qs[2] not in word_id_set:
                    H_list.append(state[qs[2]])
                else:
                    T_list.append((state[qs[0]], state[qs[1]], prod, id2out.get(qs[2], -1)))
            elif op == "HMR": state[qs[0]] = 0
        # Deduplicate H
        B_H0 = {}
        H_basis = []
        for h in H_list:
            if add_b(B_H0, h) is None: H_basis.append(h)
        m = len(T_list)
        T_prods = [p for _, _, p, _ in T_list]

        # Test ALL 1-signal shifted zero-fibers: f = t_i + h for h in {0, 1, a_i, b_i, a_i^b_i, a_i^b_i^1}
        # Note: {f = 0} is Z = M1219 ^ f!
        # Wait: if f = 1 ^ t_i, Z = t_i (pop ~250)!
        # If f = 1 ^ ((1^a_i) & b_i), Z = (1^a_i) & b_i (pop ~250)!
        # For ANY such Z, check if ANY r != i satisfies:
        #   1) On Z: t_r in (H + span{t_k : k != i, r})|_Z
        #   2) AND on Z_bar = {f = 1}: the discrepancy delta = t_r + sum_{k in D} t_k + h_Z lies in
        #      (H + span{a_k, b_k : k != i, r})|_{Z_bar}?! (Necessary condition for 1-signal reuse with linear fanout!)
        # Actually EVEN STRONGER (exact necessary condition for 1-signal reuse of f into ALL remaining products):
        # On Z = {f = 0}: t_r must be in (H + span{t_k : k != i, r})|_Z.
        # On ALL 1219 addresses: the modified space is span(H, f, {t_k, f*a_k, f*b_k : k != i, r})!
        # Since f*a_k, f*b_k are ALWAYS in f*H, a necessary condition for deleting r using f is:
        #   t_r in H + f*H + span{t_k : k != i, r}  (on ALL 1219 addresses!)
        # WAIT A SECOND!! Notice that:
        #   t_r in H + f*H + span{t_k : k != i, r}  <==>  t_r|_Z in (H + span{t_k : k != i, r})|_Z !!
        # Wait: is (H + f*H)|_{Z_bar} == ALL functions on Z_bar? No! dim(H|_{Z_bar}) = dim(H) (~97) << |Z_bar| (~950)!!
        # OH!! MY!! GOD!! WHAT A SHARP INEQUALITY!!
        # On Z = {f = 0}, f*H = 0, so it reduces to (H + T\r)|_Z.
        # On Z_bar = {f = 1}, f*H = H|_{Z_bar}, which STILL only has dim <= 97 (NOT 950!!)!
        # So the EXACT necessary condition on ALL 1219 addresses is:
        #   dim(H + f*H + T) - dim(H + f*H) < m - 1 !!
        # Let's test THAT exact full-1219-address necessary condition across ALL 4 choices of f for EVERY i in 0..m-1!
        hits = []
        min_def = 999
        for i in range(m):
            a_i, b_i, ti, _ = T_list[i]
            cands_f = [
                ("1^ti", M1219 ^ ti),
                ("1^((~a)&b)", M1219 ^ ((M1219 ^ a_i) & b_i)),
                ("1^(a&(~b))", M1219 ^ (a_i & (M1219 ^ b_i))),
                ("1^((~a)&(~b))", M1219 ^ ((M1219 ^ a_i) & (M1219 ^ b_i))),
            ]
            for fname, fv in cands_f:
                # Build basis of H + fv*H (exact on all 1219 addresses!)
                B = {}
                for h in H_basis: add_b(B, h)
                for h in H_basis: add_b(B, h & fv)
                dim_HfH = len(B)
                # Add T_prods (skipping i since ti in span(H, fv)!)
                dep_cnt = 0
                for r_idx, tv in enumerate(T_prods):
                    if r_idx == i: continue
                    if add_b(B, tv) is not None:
                        dep_cnt += 1
                if dep_cnt > 0:
                    hits.append((i, fname, (M1219 ^ fv).bit_count(), dim_HfH, dep_cnt))
                if (m - 1 - dep_cnt) < min_def:
                    min_def = m - 1 - dep_cnt
        print(f"Bank {k:2d} (m={m:3d}, dimH={len(H_basis):2d}): FULL-1219 shifted-1-signal hits={len(hits)}, min_rank={min_def}/{m-1}, sample={hits[:4]}", flush=True)

print(f"Done in {time.perf_counter()-t0:.1f}s", flush=True)
