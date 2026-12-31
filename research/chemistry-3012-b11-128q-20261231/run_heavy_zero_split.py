"""Parallel Split-Free (|R_split| = 0) Heavy-Bank 208-Paid Prefix Solver (Banks 1, 5, 7, 11).
Enforces the Split-Pair Inductive Inseparability Invariant |R_split| = 0 at every step -> u92,
then runs terminal1056 HEAD PASS automatically.
Usage: python run_heavy_zero_split.py <bank_k> <src_rel> <dst_rel> <seed> <limit> <n_workers>
"""
import os, sys, json, time, collections
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
os.environ['SCAN'] = os.environ.get('SCAN', '5000000')
os.environ['MAXC3'] = os.environ.get('MAXC3', '68')
os.environ['MAXKEEP'] = os.environ.get('MAXKEEP', '400')

AR = Path(r'C:\Users\81808\.openclaw\gvqcc\c3000\arithmetic')
sys.path.insert(0, str(AR))

_G = {}

def _init_worker(k, src_rel, row_so_far, pp_list, s0):
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['OMP_NUM_THREADS'] = '1'
    sys.path.insert(0, str(AR))
    from edge1058 import params, assignments, restrict, environment, lf, D
    S, F, _, prior, z, L = params(k, D / src_rel)
    cases0 = assignments(L, z)
    L = restrict(L, cases0[0])
    lf.opts()
    E = environment(F, L, row_so_far)
    E['O'] = L
    _G['F'] = F; _G['E'] = E; _G['pp'] = pp_list; _G['s0'] = s0; _G['lf'] = lf

def _eval_trial(j):
    from corner1055 import visible
    from edge1058 import fast
    F = _G['F']; E = _G['E']; pp = _G['pp']; s0 = _G['s0']; lf = _G['lf']
    t = pp[j % len(pp)]
    s1 = s0 + j * 1051
    rot = (j // len(pp) + j) % 8
    cand = fast(F, E, t, s1, 0, rot)
    rank0, sol, _ = lf.late(F, E, cand, s1)
    if sol:
        miss = visible(E, F, sol)
        if len(miss) == 0:
            return (j, s1, sol, [])
        return (j, s1, None, sorted(miss))
    return (j, s1, None, None)

def main():
    from corner1055 import physical_copy
    from edge1058 import params, assignments, restrict, environment, edge_catalog, lf, D, save
    import terminal1056 as t1056

    k = int(sys.argv[1])
    src_rel = sys.argv[2]
    dst_rel = sys.argv[3]
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else (770001 + 100 * k)
    limit = int(sys.argv[5]) if len(sys.argv) > 5 else 1600
    n_workers = int(sys.argv[6]) if len(sys.argv) > 6 else 8

    dst = D / dst_rel
    dst.mkdir(exist_ok=True, parents=True)
    S, F, _, prior, z, L = params(k, D / src_rel)
    cases0 = assignments(L, z)
    L = restrict(L, cases0[0])
    lf.opts()

    row = prior[:]
    n_start = len(z.s['U'])
    t0 = time.time()
    print(f"=== ZERO-SPLIT (|R|=0) Bank {k} from {src_rel} (lenU={n_start} -> 92), workers={n_workers}, limit={limit} ===", flush=True)

    for h in range(n_start + 1, 93):
        fd = dst / f'u{h}'
        fd.mkdir(exist_ok=True, parents=True)
        s0 = seed + h * 123491
        ft = fd / 'step.json'
        if ft.exists():
            sd = json.loads(ft.read_bytes())
            assert sd['prior'] == row and sd['split'] == []
            row = sd['row']
            physical_copy(S, F, z, row[len(prior):], set(), fd)
            print(f"  [RESUME] u{h} already solved (|R|=0)", flush=True)
            continue

        E = environment(F, L, row)
        pp = edge_catalog(F, E, fd, s0)
        if not pp:
            print(f"  [STOP] no planes at u{h}", flush=True)
            return
        # C-concentration inequality: each +1 in C halves hit rate, so focus on C <= Cmin + 2!
        cmin = pp[0][0]
        pp_hot = [t for t in pp if t[0] <= cmin + 2]
        if len(pp_hot) < 12:
            pp_hot = pp[:min(24, len(pp))]
        print(f"  [u{h}] planes={len(pp)} -> hot={len(pp_hot)} (Cmin={cmin}, hot_Cmax={pp_hot[-1][0]}), elapsed={time.time()-t0:.1f}s", flush=True)

        found_sol = None; found_j = -1; miss_hist = collections.Counter()
        batch_sz = n_workers * 4

        with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(k, src_rel, row, pp_hot, s0)) as ex:
            for base_j in range(0, limit, batch_sz):
                end_j = min(limit, base_j + batch_sz)
                futs = [ex.submit(_eval_trial, j) for j in range(base_j, end_j)]
                for fut in as_completed(futs):
                    j, s1, sol, miss = fut.result()
                    if miss is not None: miss_hist[len(miss)] += 1
                    if sol is not None and found_sol is None:
                        found_sol = sol; found_j = j
                if found_sol is not None: break
                print(f"    u{h} tried {end_j}/{limit} | miss_hist={dict(miss_hist)} | t={time.time()-t0:.1f}s", flush=True)

        if found_sol is None:
            print(f"  [FAIL] no |R|=0 hit at u{h} in {limit} trials | miss_hist={dict(miss_hist)} | t={time.time()-t0:.1f}s", flush=True)
            return

        physical_copy(S, F, z, row[len(prior):] + [found_sol], set(), fd)
        save(ft, dict(prior=row, row=row + [found_sol], seed=s0, hit=found_j, split=[], missing=[], source=src_rel))
        row = row + [found_sol]
        print(f"  [HIT!] u{h} solved at j={found_j} with |R|=0! miss_hist={dict(miss_hist)} | t={time.time()-t0:.1f}s", flush=True)

    print(f"=== Bank {k} REACHED u92 WITH |R_split|=0 in {time.time()-t0:.1f}s! Running terminal1056... ===", flush=True)
    t1056.tests(k, f'{dst_rel}/u92', 0)
    print(f"=== Bank {k} TERMINAL1056 HEAD PASS! ===", flush=True)

if __name__ == '__main__':
    main()
