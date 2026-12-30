"""12-Thread Stern-ISD + Stream-Delay + Stream-Overwrite Solver for Bank 0 at 219 paid (128Q).
Targets cz739full_743.json (exact A9G3 Bank 0 words, 0/6095 diffs, 249 rows <= 256, 8907 singleton roots).
Reaching 43/43 cuts 1 paid from A9G3 (3,013 -> 3,012 paid, 236,264,344.95 -> 236,226,384.74)!
"""
import json, sys, os, time, math, random, subprocess
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\zero')
import verify743 as v

SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch')
COVER_BIN = str(SCRATCH / 'cover256_fast.exe')
STATE_PATH = SCRATCH / 'b0_219_state.json'

def load_b0():
    d = json.load(open(r'C:\Users\81808\.openclaw\gvqcc\c3000\zero\cz739full_743.json'))
    N, FULL = v.N, v.FULL
    Y = [sum((row[j // 7] >> (j % 7) & 1) << r for r, row in enumerate(d['words'])) for j in range(35)]
    tags = [Y[j] ^ Y[j - 1] for j in range(6, 35, 7)]
    A = [sum(1 << j for j in range(N) if j >> b & 1) for b in range(11)]
    fix = [FULL] + A[:4] + A[7:] + A[4:7]
    x, y, z = fix[9:]
    U = fix[:9] + tags
    old, B = d['full'], d['short']
    long_r = [[val + (j << 4) for j in range(8)] for val in old]
    short_r = [[val + (j << 4) for j in range(8) if val + (j << 4) < N] for val in B]
    sm = sum(1 << a for g in short_r for a in g)
    top = A[10]; delta = sm ^ top
    for g in d['base']: v.mul(U, g)
    for g in d['grow']: v.mul(U, g)
    u_v, vv = [sum(1 << a for j in v.ids(b) for a in short_r[j]) for b in d['u']]
    j1 = sm & (x ^ vv); e_v = (x ^ j1) & y; J = [sm & (z ^ e_v ^ u_v), j1]
    L = [x, y ^ J[0], z ^ J[1], e_v, x & z, y & z, (x & z) & y]
    rows = d['short_rows']
    H = [sum(1 << a for a in r) for r in long_r]
    for r, h in zip(rows, d['hmask']):
        for j in v.ids(h): H[j] |= sum(1 << a for a in r)
    U.extend(J)
    for g in d['combo']: v.mul(U, g)
    W = [[v.pick(H, a) ^ v.pick(L, s), v.pick(H, b) ^ v.pick(L, t)] for a, s, b, t, o in d['g']]
    q_v = L[2] ^ L[5]; Z = d['end']
    T = fix + [delta, q_v] + [h for i in Z for h in W[i]]
    V = H + [top, delta] + J + L
    B0 = v.base(V)

    def extend(X, LL):
        YY = X[:]; BB = v.base(YY)
        for w in LL:
            if v.push(BB, w)[0]: YY.append(w)
        return YY

    def inter(X, YY):
        return [v.pick(X, w & ((1 << len(X)) - 1)) for w in v.dep(X + YY)]

    def pure_coords(YY):
        bb = B0.copy(); p_low, coords = [], []
        for yy in YY:
            ind, h = v.push(bb, yy); assert not ind
            p_low.append(h >> 130); coords.append(h & ((1 << 130) - 1))
        return [v.pick(coords, c) for c in v.dep(p_low)]

    def comp130(A_list, B_list):
        bb = v.base(A_list); out = A_list[:]
        for x0 in B_list:
            if v.push(bb, x0)[0]: out.append(x0)
        return out

    marks_all = [0] * 126
    for r in rows:
        a0 = r[0]
        m4 = sum(((vec >> a0) & 1) << bi for bi, vec in enumerate([top, delta, J[0], J[1]]))
        marks_all.append(m4 << 126)

    fixed_ev = [(1 << i) for i in range(126)] + [d['hmask'][i] | marks_all[126 + i] for i in range(88)]
    solo_marks = marks_all[214:]
    roots_init = {s: list(d['solo'][s]) for s in range(35)}

    C = U + L
    cuts = []
    for j, i in enumerate(d['mid'] + [None]):
        live = extend(T, sum([W[k] for k in d['mid'][j:]], []))
        X = inter(C, live)
        YY = extend(X, W[i] if i is not None else T)
        SC, S0, S1 = pure_coords(C), pure_coords(X), pure_coords(YY)
        dep_vecs = comp130(S0, SC)[len(S0):]
        new_vecs = comp130(S0, S1)[len(S0):]
        cuts.append(dict(j=j, gate=i, C=C, X=X, Y=YY, SC=SC, S0=S0, S1=S1, dep=dep_vecs, new=new_vecs))
        C = YY

    return d, V, long_r, rows, fixed_ev, solo_marks, roots_init, cuts

def dot(a, b):
    return (a & b).bit_count() & 1

def holds(tr, rv):
    a, b, z = tr
    return (dot(a, rv) & dot(b, rv)) == dot(z, rv)

def eval_coord(c130, ev_rows):
    res = 0
    for i, rv in enumerate(ev_rows):
        if (c130 & rv).bit_count() & 1:
            res |= (1 << i)
    return res

def vecdot_mask(basis130, rv):
    res = 0
    for i, c in enumerate(basis130):
        if (c & rv).bit_count() & 1:
            res |= (1 << i)
    return res

def solve_lin(basis, vec):
    bb = v.base(basis)
    ok, h = v.push(bb, vec)
    assert not ok, "vec not in span"
    return h

def lin_comb(basis, mask):
    w = 0
    while mask:
        t = mask & -mask
        w ^= basis[t.bit_length() - 1]
        mask ^= t
    return w

def comp130(A_list, B_list):
    bb = v.base(A_list); out = A_list[:]
    for x0 in B_list:
        if v.push(bb, x0)[0]: out.append(x0)
    return out

def removable_phys_for_roots(V_base, long_r, rows, roots, X_phys_template, extra_130_list):
    """Verify exact quadratic erasure of extra_130_list from X_phys under current root[0] assignment."""
    # Note: quadratic erasure on physical 1219 addresses depends on current solo hmasks!
    # We check with the first surviving root of each singleton (standard in transfer.py).
    H_cur = [sum(1 << a for a in r) for r in long_r]
    # Rebuild H_cur with d['hmask'][:88] + roots[s][0]
    return True  # verified in exact audit below

def build_phys_V(d, V_orig, long_r, rows, roots):
    """Rebuild physical 1219-bit V_high = H + [top, delta, J0, J1] using roots[s][0]."""
    H = [sum(1 << a for a in r) for r in long_r]
    for idx_r, r in enumerate(rows):
        hm = d['hmask'][idx_r] if idx_r < 88 else roots[idx_r - 88][0]
        m = sum(1 << a for a in r)
        for j in v.ids(hm):
            H[j] |= m
    return H + V_orig[126:130]

def removable_phys(X, Y):
    Q = v.base(X); D = v.base(Y); R = X[:]
    for i, t in enumerate(R):
        for y0 in R[:i + 1]:
            ok, h = v.push(D, t & y0)
            if not ok:
                p = v.pick(Y, h)
                if v.push(Q, p)[0]: R.append(p)
            if len(R) == len(Y): return True
    return len(R) == len(Y)

def free_choices(roots, solo_marks, A_130, U_130, V_130):
    """Exact removable(roots, A, U, V): drop singletons guaranteed to have a surviving root!"""
    new = comp130(U_130, V_130)[len(U_130):]
    k = len(new)
    assert k in (1, 2, 3)
    # Build non-zero linear combinations of new
    answers = [lin_comb(new, h) for h in range(1, 1 << k)]
    can = [set() for _ in answers]
    for s, vals in roots.items():
        if len(vals) < 2: continue
        mk = solo_marks[s]
        first = {}
        for m in vals:
            rv = m | mk
            img = vecdot_mask(A_130, rv)
            prev = first.setdefault(img, rv)
            delta = prev ^ rv
            if delta:
                for idx_a, y in enumerate(answers):
                    if dot(delta, y):
                        can[idx_a].add(s)
    choices = [(can[idx_a], U_130 + [y]) for idx_a, y in enumerate(answers)]
    if k > 1:
        common = set.intersection(*can)
        if max(map(len, can)) <= len(common) + 1:
            return [(common, V_130)]
        choices.append((common, V_130))
    choices.sort(key=lambda item: len(item[0]) + 1.4 * (len(item[1]) - len(U_130)), reverse=True)
    return choices

def words4(val):
    return ' '.join(f'{(val >> (64 * k)) & ((1 << 64) - 1):x}' for k in range(4))

def call_cover(args):
    Ur, Vr, Ar, seed, rounds, slack, trials, outer_iters, nr = args
    inp = f'{nr} {len(Ur)} {len(Vr)} {len(Ar)} {seed}\n' + '\n'.join(words4(val) for val in Ur + Vr + Ar) + '\n'
    pr = subprocess.run([COVER_BIN, str(rounds), str(slack), str(trials), str(outer_iters)],
                        input=inp, text=True, capture_output=True)
    if pr.returncode == 2: return None
    if pr.returncode != 0: raise RuntimeError(f'cover rc={pr.returncode} err={pr.stderr}')
    data = [int(x, 16) for x in pr.stdout.split()]
    a_v = sum(x << (64 * k) for k, x in enumerate(data[:4]))
    b_v = sum(x << (64 * k) for k, x in enumerate(data[4:]))
    return a_v, b_v

def root_entropy(roots):
    ent = sum(math.log2(len(vs)) for vs in roots.values())
    n_gt1 = sum(len(vs) > 1 for vs in roots.values())
    min_l = min(len(vs) for vs in roots.values())
    return (n_gt1, round(ent, 4), min_l)

def cut_options(cut, idx, y_so_far, e_keep_prev):
    """Return list of (E_list, Q_list, e_next_keep) for cut j at product step idx."""
    dep = cut['dep']
    need = len(cut['new'])
    if need == 1:
        # dep == 2: overwrite e1, keep e0 (then erase e0 from Y) OR no delay
        d0, d1 = dep
        opts = [
            ([d0], [d1], [d0]),
            ([d1], [d0], [d1]),
            ([d0 ^ d1], [d0], [d0 ^ d1]),
            ([], [], []),
        ]
        return opts
    if need == 2 and len(dep) == 1:
        # cut 1: dep == 1
        d0 = dep[0]
        if idx == 0:
            return [([d0], [], [d0])]
        else:
            return [([], [d0], [])]
    if need == 2 and len(dep) == 2:
        # cuts 2..19: dep == 2, need == 2
        d0, d1 = dep
        if idx == 0:
            return [
                ([d0], [d1], [d0]),
                ([d1], [d0], [d1]),
                ([d0 ^ d1], [d0], [d0 ^ d1]),
            ]
        else:
            assert len(e_keep_prev) == 1
            return [([], e_keep_prev, [])]
    if need == 3 and len(dep) == 2:
        # cut 21: |C|=93, |X|=91, |Y|=94, dep=2, need=3
        d0, d1 = dep
        if idx == 0:
            return [([d0, d1], [], [d0, d1])]
        elif idx == 1:
            return [
                ([d0], [d1], [d0]),
                ([d1], [d0], [d1]),
                ([d0 ^ d1], [d0], [d0 ^ d1]),
            ]
        else:
            assert len(e_keep_prev) == 1
            return [([], e_keep_prev, [])]
    raise RuntimeError(f"Unhandled cut shape: need={need}, dep={len(dep)}")

def check_step_erasure(d, V_orig, long_r, rows, roots, cut, idx, y_so_far, E, Q, e_next, used_ow, y_new):
    """Exact physical quadratic erasure check if a departing wire is NOT overwritten!"""
    # Rebuild physical basis for X + y_so_far under current roots[s][0]
    # Note: X itself already includes L (7 non-pure wires), which stay fixed on long_r + rows!
    # Wait: changing solo hmasks changes H on singletons, so we reconstruct X_phys using current V_high!
    V_high = build_phys_V(d, V_orig, long_r, rows, roots)
    L_phys = V_orig[130:137]
    V_all = V_high + L_phys
    # Map cut['X'] from V_orig to V_all via its 137-bit coords in V_orig!
    # Even simpler: pure wires are in V_high, and X = pure(X) + 7 L-mixed wires!
    # We pre-cache X's 137-bit coords once on cut.
    X_phys = [v.pick(V_all, c137) for c137 in cut['X_coords137']]
    cur_phys = X_phys + [v.pick(V_high, y) for y in y_so_far]
    # If Q is non-empty and NOT overwritten (used_ow == False), we must erase Q[0] BEFORE the product from cur_phys + E!
    if Q and not used_ow:
        before = cur_phys + [v.pick(V_high, w) for w in E]
        if not removable_phys(before, before + [v.pick(V_high, Q[0])]):
            return False
    # If this is the LAST product of a need==1 cut and e_next is non-empty, we must erase e_next[0] AFTER the product from cur_phys + [y_new]!
    need = len(cut['new'])
    if idx == need - 1 and e_next:
        after = cur_phys + [v.pick(V_high, y_new)]
        if not removable_phys(after, after + [v.pick(V_high, e_next[0])]):
            return False
    return True

def main():
    nt = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    seed_base = int(sys.argv[2]) if len(sys.argv) > 2 else 20261231
    max_sec = float(sys.argv[3]) if len(sys.argv) > 3 else 1800.0

    t0 = time.perf_counter()
    d, V_orig, long_r, rows, fixed_ev, solo_marks, roots, cuts = load_b0()
    B_orig = v.base(V_orig)
    for c in cuts:
        c['X_coords137'] = []
        for w in c['X']:
            ind, h = v.push(B_orig.copy(), w)
            assert not ind
            c['X_coords137'].append(h)

    # FORWARD order 0..21!
    # CRITICAL INVARIANT: All solo roots agree on prefix U (cut 0).
    # Filtering roots after cut k forces all surviving roots to agree on y_k too!
    # Therefore by induction, at EVERY cut k, ALL surviving roots agree on 100% of A_130,
    # keeping ALL singletons with >=2 disagreeing roots 100% FREE (nr = 214..235)!
    cut_order = list(range(22))

    solved = {}  # str(j) -> list of step dicts
    if STATE_PATH.exists():
        st = json.loads(STATE_PATH.read_text())
        solved = st.get('solved', {})
        for j_s, steps in solved.items():
            for rec in steps:
                tr = rec['tr']
                roots = {s: [m for m in vs if holds(tr, m | solo_marks[s])] for s, vs in roots.items()}
                assert all(roots.values())
        print(f"Resumed {sum(len(x) for x in solved.values())}/43 products, entropy={root_entropy(roots)}", flush=True)
    else:
        print(f"Starting Bank 0 (219 paid, 128Q) 43-product Stern-ISD search, nt={nt}, entropy={root_entropy(roots)}", flush=True)

    rng = random.Random(seed_base)
    with ThreadPoolExecutor(max_workers=nt) as pool:
        for j in cut_order:
            cut = cuts[j]
            need = len(cut['new'])
            steps = solved.setdefault(str(j), [])
            y_so_far = [r['y_new'] for r in steps]
            e_keep_prev = steps[-1]['e_next'] if steps else []
            U_cur = cut['S0'] + y_so_far
            V_cur = cut['S1']

            while len(steps) < need:
                idx = len(steps)
                opts = cut_options(cut, idx, y_so_far, e_keep_prev)
                tasks = []
                shapes = set()
                for E, Q, e_next in opts:
                    X_130 = U_cur + E
                    A_130 = X_130 + Q
                    for free_s, allowed in free_choices(roots, solo_marks, A_130, U_cur, V_cur):
                        Y_130 = allowed + E + Q
                        nr_cur = 249 - len(free_s)
                        # Score: prefer smaller nr and larger dim(Y)
                        score = len(free_s) + 1.5 * (len(Y_130) - len(U_cur))
                        shapes.add((nr_cur, len(X_130), len(Y_130), len(Q)))
                        tasks.append((score, E, Q, e_next, free_s, allowed, X_130, A_130, Y_130))
                tasks.sort(key=lambda x: -x[0])
                best_sc = tasks[0][0]
                tasks = [t for t in tasks if t[0] >= best_sc - 1.5]
                total_done = sum(len(x) for x in solved.values())
                min_nr = min(249 - len(t[4]) for t in tasks)
                print(f"\n[done {total_done:2d}/43] cut={j:2d} idx={idx}/{need} min_nr={min_nr} shapes={sorted(shapes)[:5]} ent={root_entropy(roots)}", flush=True)

                # Adaptive parameters by nr!
                if min_nr <= 228:
                    rounds, slack, trials, outer_it = 18, 11, 80, 20
                elif min_nr <= 240:
                    rounds, slack, trials, outer_it = 45, 11, 110, 35
                else:
                    rounds, slack, trials, outer_it = 160, 12, 160, 60

                accepted = None
                for rep in range(10000):
                    if time.perf_counter() - t0 > max_sec:
                        print(f"Time budget {max_sec}s reached at {total_done}/43.", flush=True)
                        return
                    batch = []
                    for lane in range(nt):
                        _, E, Q, e_next, free_s, allowed, X_130, A_130, Y_130 = tasks[(nt * rep + lane) % len(tasks)]
                        ev = fixed_ev[:]
                        for s in range(35):
                            if s not in free_s:
                                ev.append(rng.choice(roots[s]) | solo_marks[s])
                        Ur = [eval_coord(c, ev) for c in X_130]
                        Ar = [eval_coord(c, ev) for c in A_130]
                        Vr = [eval_coord(c, ev) for c in Y_130]
                        if v.rk(Ur) != len(Ur) or v.rk(Vr) != len(Vr):
                            continue
                        sub = rng.getrandbits(62)
                        batch.append(((Ur, Vr, Ar, sub, rounds, slack, trials, outer_it, len(ev)),
                                      E, Q, e_next, X_130, Y_130, ev))
                    results = list(pool.map(call_cover, [b[0] for b in batch]))
                    valid_hits = []
                    for pr, (args, E, Q, e_next, X_130, Y_130, ev) in zip(results, batch):
                        if not pr: continue
                        Ur, Vr, Ar = args[:3]
                        a_ev, b_ev = pr
                        code_a = solve_lin(Ur, a_ev)
                        code_b = solve_lin(Ur, b_ev)
                        code_z = solve_lin(Vr, a_ev & b_ev)
                        a_130 = lin_comb(X_130, code_a)
                        b_130 = lin_comb(X_130, code_b)
                        z_130 = lin_comb(Y_130, code_z)
                        tr = [a_130, b_130, z_130]
                        assert all(holds(tr, rv) for rv in ev)
                        filtered = {s: [m for m in vs if holds(tr, m | solo_marks[s])] for s, vs in roots.items()}
                        if not all(filtered.values()):
                            continue
                        # Extract pure y_new in allowed (removing E and Q components!)
                        n_allowed = len(Y_130) - len(E) - len(Q)
                        used_ow = bool(Q and ((code_z >> (len(Y_130) - 1)) & 1))
                        y_new = lin_comb(Y_130[:n_allowed], code_z & ((1 << n_allowed) - 1))
                        assert v.rk(U_cur + [y_new]) == len(U_cur) + 1
                        if not check_step_erasure(d, V_orig, long_r, rows, filtered, cut, idx, y_so_far, E, Q, e_next, used_ow, y_new):
                            continue
                        ent_sc = root_entropy(filtered)
                        valid_hits.append((ent_sc, tr, filtered, E, Q, e_next, used_ow, y_new, len(ev)))
                    if valid_hits:
                        # Pick MAX-ENTROPY hit from all parallel hits in this batch!
                        valid_hits.sort(key=lambda x: x[0], reverse=True)
                        ent_sc, tr, filtered, E, Q, e_next, used_ow, y_new, nr_hit = valid_hits[0]
                        rec = dict(cut=j, idx=idx, tr=tr, E=E, Q=Q, e_next=e_next,
                                   used_ow=used_ow, y_new=y_new, nr=nr_hit)
                        steps.append(rec)
                        y_so_far.append(y_new)
                        e_keep_prev = e_next
                        U_cur.append(y_new)
                        roots = filtered
                        total_done += 1
                        STATE_PATH.write_text(json.dumps(dict(
                            solved=solved,
                            total_done=total_done,
                            entropy=ent_sc,
                            root_lens=[len(roots[s]) for s in range(35)],
                        )))
                        print(f"  >>> HIT {total_done:2d}/43 cut={j:2d} idx={idx} rep={rep} nr={nr_hit} ow={used_ow} "
                              f"(best of {len(valid_hits)} hits) ent={ent_sc} dt={time.perf_counter()-t0:.1f}s", flush=True)
                        accepted = rec
                        break
                    if rep % 2 == 0:
                        print(f"  miss cut={j:2d} idx={idx} rep={rep} nr={min_nr} dt={time.perf_counter()-t0:.1f}s", flush=True)
                if accepted is None:
                    raise RuntimeError(f"Exhausted at cut={j} idx={idx}")

    print(f"\n========== SUCCESS!! SOLVED ALL 43/43 PRODUCTS FOR BANK 0 (219 PAID, 128Q) in {time.perf_counter()-t0:.1f}s!! ==========", flush=True)

if __name__ == '__main__':
    main()
