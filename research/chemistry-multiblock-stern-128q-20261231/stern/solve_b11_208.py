"""12-Thread coverwide_mitm2 (LT=10) + Hardest-First + Max-Entropy Solver for Bank 11 at 208 paid (128Q).
Targets c3000/arithmetic/b1059_11b/u92 (n_f8=122, nr=259, lenU=92/92, 33 stream products, emitter-ready via emit1066.py!).
Reaching 33/33 cuts 1 paid from A9G3 Bank 11 (209 -> 208 paid => 3,012 paid, 236,226,384.74)!
"""
import sys, os, time, math, random, subprocess
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\arithmetic')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\a64')
sys.path.insert(0, r'C:\Users\81808\.openclaw\gvqcc\c3000\overwrite')
import carry1062 as c1062

SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch')
COVER_BIN = str(SCRATCH / 'coverwide_mitm2.exe')

def words5(v):
    return ' '.join(f'{(v >> (64 * i)) & ((1 << 64) - 1):x}' for i in range(5))

def call_cover(args):
    Ur, Vr, Ar, seed, rounds, slack, trials, outer_it, nr = args
    inp = f'{nr} {len(Ur)} {len(Vr)} {len(Ar)} {seed}\n' + '\n'.join(words5(v) for v in Ur + Vr + Ar) + '\n'
    pr = subprocess.run([COVER_BIN, str(rounds), str(slack), str(trials), str(outer_it)],
                        input=inp, text=True, capture_output=True)
    if pr.returncode == 2: return None
    if pr.returncode != 0: raise RuntimeError(f'cover rc={pr.returncode} err={pr.stderr}')
    data = [int(x, 16) for x in pr.stdout.split()]
    a_v = sum(x << (64 * i) for i, x in enumerate(data[:5]))
    b_v = sum(x << (64 * i) for i, x in enumerate(data[5:]))
    return a_v, b_v

def root_entropy(roots):
    ent = sum(math.log2(len(vs)) for vs in roots.values())
    n_gt1 = sum(len(vs) > 1 for vs in roots.values())
    return (n_gt1, round(ent, 3), sum(len(vs) for vs in roots.values()))

def main():
    nt = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261231
    max_sec = float(sys.argv[3]) if len(sys.argv) > 3 else 3600.0
    src_rel = sys.argv[4] if len(sys.argv) > 4 else 'b1059_11b/u92'
    bank_k = int(sys.argv[5]) if len(sys.argv) > 5 else 11
    out_dir = Path(sys.argv[6]) if len(sys.argv) > 6 else (SCRATCH / 'b11_208_out')
    out_dir.mkdir(exist_ok=True, parents=True)

    t0 = time.perf_counter()
    z = c1062.load_case(bank_k, src_rel)
    c1062.tr.oldpath = lambda k: c1062.D / src_rel
    c1062.bind()
    tr = c1062.tr

    c, d, o, h, e, t, marks, roots = c1062.ang.loadset(c1062.D / src_rel, out_dir)
    c1062.save_packet(c, d, o, roots, h, e, t, out_dir)
    plan = c.plans

    # FORWARD order 1..18: all 231 singleton roots agree on prefix U (stage 1)!
    # By induction, filtering roots after stage j keeps all surviving roots agreeing on A at stage j+1!
    stages = list(range(1, len(plan)))
    print(f"Bank {bank_k} ({src_rel}) nr={len(c.rows)} stages={stages} nt={nt} ent={root_entropy(roots)}", flush=True)

    rng = random.Random(seed)
    with ThreadPoolExecutor(max_workers=nt) as pool:
        for j in stages:
            held, keep, target, begin, V = plan[j]
            U = begin[:]
            for i, tri in enumerate(h.get(j, [])):
                U.append(tr.direction(tr.adjusted(tri, tr.stage_target(t, j, i)), U, V, e.get(j, []) if i == 0 else []))
            while len(U) < len(V):
                idx = len(U) - len(begin)
                opts = c1062.ang.choices(c, plan, j, idx, U, e)
                tasks = []; seen_shapes = set()
                for E, Q in opts:
                    X = U + E; A = X + Q
                    for free, allowed in tr.removable(roots, A, U, V):
                        Y = allowed + E + Q
                        key = (len(c.rows) - len(free), len(X), len(Y), len(Q))
                        seen_shapes.add(key)
                        tasks.append((len(free) + 1.5 * (len(Y) - len(U)), E, Q, free, allowed))
                tasks.sort(key=lambda v: -v[0])
                tasks = [v for v in tasks if v[0] >= tasks[0][0] - 1.5]
                done_cnt = sum(len(v) for v in h.values())
                min_nr = min(len(c.rows) - len(v[3]) for v in tasks)
                print(f"\n[done {done_cnt:2d}/33] stage={j:2d} idx={idx}/{len(V)-len(begin)} min_nr={min_nr} shapes={sorted(seen_shapes)[:5]} ent={root_entropy(roots)}", flush=True)

                if min_nr <= 245:
                    rounds, slack, trials, outer_it = 25, 12, 100, 40
                elif min_nr <= 253:
                    rounds, slack, trials, outer_it = 80, 14, 160, 60
                else:
                    rounds, slack, trials, outer_it = 240, 14, 200, 80

                found = False
                for rep in range(100000):
                    if time.perf_counter() - t0 > max_sec:
                        print(f"Time budget {max_sec}s reached at {done_cnt}/33.", flush=True)
                        return
                    batch = []
                    for lane in range(nt):
                        _, E, Q, free, allowed = tasks[(nt * rep + lane) % len(tasks)]
                        X = U + E; A = X + Q; Y = allowed + E + Q
                        ev = [marks[i] | (rng.choice(roots[i]) if i in roots else p) for i, p in enumerate(c.P) if i not in free]
                        Ur = [tr.vecdot(ev, z0) for z0 in X]
                        Ar = [tr.vecdot(ev, z0) for z0 in A]
                        Vr = [tr.vecdot(ev, z0) for z0 in Y]
                        assert tr.rank(Vr) == len(Vr) and tr.rank(Ar) == len(Ar)
                        sub = rng.getrandbits(62)
                        batch.append(((Ur, Vr, Ar, sub, rounds, slack, trials, outer_it, len(ev)), E, Q, X, Y, ev))
                    results = list(pool.map(call_cover, [b[0] for b in batch]))
                    valid_hits = []
                    for pr, (args, E, Q, X, Y, ev) in zip(results, batch):
                        if not pr: continue
                        Ur, Vr, Ar, sub = args[:4]
                        a_ev, b_ev = pr
                        code = tr.solve(Vr, a_ev & b_ev)[0]
                        u_ow = Q[0] if Q and (code >> (len(Y) - 1)) else 0
                        tri = [tr.lin(X, tr.solve(Ur, z0)[0]) for z0 in (a_ev, b_ev)] + [tr.lin(Y, code)]
                        assert all(tr.holds(tri, v0) for v0 in ev)
                        filtered = {i: [m for m in vs if tr.holds(tri, m | marks[i])] for i, vs in roots.items()}
                        if not all(filtered.values()): continue
                        new_dir = tr.direction(tr.adjusted(tri, u_ow), U, V, E)
                        valid_hits.append((root_entropy(filtered), tri, filtered, E, u_ow, new_dir, len(ev), sub))
                    if valid_hits:
                        valid_hits.sort(key=lambda x: x[0], reverse=True)
                        ent_sc, tri, filtered, E, u_ow, new_dir, nr_hit, sub = valid_hits[0]
                        h.setdefault(j, []).append(tri)
                        if E: e[j] = E
                        t.setdefault(j, [0, 0])[idx] = u_ow
                        roots = filtered; U.append(new_dir)
                        done_cnt += 1
                        print(f"  >>> HIT {done_cnt:2d}/33 stage={j:2d} idx={idx} rep={rep} nr={nr_hit} ow={bool(u_ow)} "
                              f"(best of {len(valid_hits)} hits) ent={ent_sc} dt={time.perf_counter()-t0:.1f}s", flush=True)
                        c1062.save_packet(c, d, o, roots, h, e, t, out_dir)
                        found = True
                        break
                    if rep % 2 == 0:
                        print(f"  miss stage={j:2d} idx={idx} rep={rep} nr={min_nr} dt={time.perf_counter()-t0:.1f}s", flush=True)
                if not found:
                    raise RuntimeError(f"Exhausted stage={j} idx={idx}")
    print(f"\n========== SUCCESS!! SOLVED ALL 33/33 PRODUCTS FOR BANK {bank_k} (208 PAID, 128Q) in {time.perf_counter()-t0:.1f}s!! ==========", flush=True)

if __name__ == '__main__':
    main()
