# Official-equivalent parallel driver for the InvSqrt verifier (Windows has no fork, so the official
# _run_parallel falls back to serial).  Re-implements verify() chunk-for-chunk with the SAME seeds,
# the same per-chunk km.Simulator and the same checks; chunks are spread over spawn workers.
# Imports the official module only for its helpers (reference_values, to_bits, ... ) -- it does not
# change any rule.  Usage:
#   python -I inv_par.py <circuit.kmb> [--shots-per-x 64] [--salt STR] [--workers 6] [--max-chunks N] [--out result.json]
import sys, os, io, json, math, time, hashlib, argparse
import numpy as np
import multiprocessing as mp

VERDIR = 'C:/Users/81808/.openclaw/gvqcc/verifiers/invsqrt'
BATCH = 256
BATCHES_PER_CHUNK = 64

_G = {}


CACHE = 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand/cache'


def ensure_tables(V, spec):
    """target/tol tables (3,133,452 x uint64 each, 25 MB each) computed once, then memory-mapped."""
    os.makedirs(CACHE, exist_ok=True)
    pt, pl = CACHE + '/target_%d.npy' % spec.max_x, CACHE + '/tol_%d.npy' % spec.max_x
    if not (os.path.exists(pt) and os.path.exists(pl)):
        target, tol = V.reference_values(spec, np.arange(1, spec.max_x + 1, dtype=np.uint64))
        np.save(pt + '.tmp.npy', target); os.replace(pt + '.tmp.npy', pt)
        np.save(pl + '.tmp.npy', tol); os.replace(pl + '.tmp.npy', pl)
    return pt, pl


def _init(path, shots_per_x, pt, pl):
    sys.path.insert(0, VERDIR)
    import verify_submission_invsqrt as V
    import kickmix as km
    circuit = km.Circuit.from_file(path)
    spec = V.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=shots_per_x)
    x_reg, scratch = V.validate_registers(circuit, spec)
    target = np.load(pt, mmap_mode='r')
    tol = np.load(pl, mmap_mode='r')
    _G.update(V=V, km=km, circuit=circuit, spec=spec, x_reg=x_reg, scratch=scratch, target=target, tol=tol)


def _chunk(task):
    V, km, circuit, spec = _G['V'], _G['km'], _G['circuit'], _G['spec']
    x_reg, scratch, target, tol = _G['x_reg'], _G['scratch'], _G['target'], _G['tol']
    ci, chunk_start, chunk_stop, sim_seed = task
    sim = km.Simulator(batch_size=BATCH, debug_print=False, counting_operations=True, seed=sim_seed)
    min_margin = 1 << 64
    worst = (-1.0, 0)
    fails = []
    for start in range(chunk_start, chunk_stop, BATCH):
        xs = V.sample_shots(spec, start, start + BATCH)
        sim.clear_for_shot()
        sim.write_across_shots(x_reg, V.to_bits(xs, spec.width))
        sim.do(circuit)
        if not np.array_equal(V.from_bits(sim.read_across_shots(x_reg)), xs):
            fails.append(('x_not_restored', int(xs[0])))
            continue
        if len(scratch):
            dirty = sim.read_across_shots(scratch).any(axis=1)
            if dirty.any():
                fails.append(('scratch_dirty', int(np.argmax(dirty)), int(xs[0])))
                continue
        theta = np.array([V.half_turns_to_units(sim.read_shot_phase(i)) for i in range(BATCH)], dtype=np.uint64)
        allowed = np.asarray(tol[xs - np.uint64(1)])
        error = (theta - np.asarray(target[xs - np.uint64(1)])).view(np.int64)
        used = np.abs(error).view(np.uint64)
        bad = np.flatnonzero(used > allowed)
        if len(bad):
            i = int(bad[0])
            fails.append(('phase', int(xs[i]), float(error[i]) / 2.0 ** 64, int(len(bad))))
        ratio = np.divide(used, allowed, out=np.zeros(BATCH), where=allowed > 0)
        min_margin = min(min_margin, int((allowed - used).min()))
        worst = max(worst, (float(ratio.max()), -int(xs[ratio == ratio.max()].min())))
    stats = sim.operation_statistics()
    return (ci, min_margin, worst, int(stats.num_toffoli_like), int(stats.num_t_like),
            int(stats.num_z_pow(min_clifford_hierarchy_level=4)), fails)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('circuit')
    ap.add_argument('--shots-per-x', type=int, default=64)
    ap.add_argument('--salt', default='')
    ap.add_argument('--seed', type=int, default=None)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--max-chunks', type=int, default=None, help='debug: only the first N chunks (NOT a verification)')
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    sys.path.insert(0, VERDIR)
    import verify_submission_invsqrt as V
    import kickmix as km
    circuit = km.Circuit.from_file(a.circuit)
    spec = V.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=a.shots_per_x)
    num_shots = spec.num_shots
    assert num_shots % BATCH == 0
    circuit_hash = V._circuit_sha256(circuit)
    base_seed = V._initial_seed(circuit_hash, a.salt) if a.seed is None else int(a.seed)
    chunk_shots = BATCHES_PER_CHUNK * BATCH
    starts = list(range(0, num_shots, chunk_shots))
    seeds = np.random.SeedSequence(base_seed, pool_size=8).generate_state(4 * len(starts), dtype=np.uint64).reshape(-1, 4)
    tasks = [(i, s, min(s + chunk_shots, num_shots), int.from_bytes(seeds[i], 'little')) for i, s in enumerate(starts)]
    if a.max_chunks:
        tasks = tasks[:a.max_chunks]
    pt, pl = ensure_tables(V, spec)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from heavy import heavy
    t0 = time.time()
    results = []
    ctx = mp.get_context('spawn')
    with heavy('inv_par ' + os.path.basename(a.circuit)):
        t0 = time.time()
        with ctx.Pool(a.workers, initializer=_init, initargs=(a.circuit, a.shots_per_x, pt, pl)) as pool:
            for k, r in enumerate(pool.imap_unordered(_chunk, tasks, chunksize=2)):
                results.append(r)
                if (k + 1) % max(1, len(tasks) // 20) == 0:
                    print('  %d/%d chunks, %.0fs' % (k + 1, len(tasks), time.time() - t0), file=sys.stderr, flush=True)
    results.sort(key=lambda r: r[0])
    fails = [f for r in results for f in r[6]]
    done_shots = sum(t[2] - t[1] for t in tasks)
    min_margin = min(r[1] for r in results)
    worst = max(r[2] for r in results)
    toffoli_count = sum(r[3] for r in results) / done_shots
    t_base = sum(r[4] for r in results) / done_shots
    n_rot = sum(r[5] for r in results) / done_shots
    eps = math.pi * min_margin / 2 ** 64 / n_rot if n_rot else None
    out = dict(circuit=os.path.basename(a.circuit), circuit_sha256=circuit_hash, salt=a.salt, shots_per_x=a.shots_per_x,
               verified_shots=done_shots, complete=(not a.max_chunks), num_qubits=circuit.num_qubits,
               toffoli_count=toffoli_count, t_count=t_base, rotation_count=n_rot,
               max_toffoli_count=circuit.operation_statistics().num_toffoli_like,
               min_margin_units=min_margin, worst_error_over_tolerance=worst[0], worst_x=-worst[1],
               n_failures=len(fails), first_failures=fails[:5], seconds=round(time.time() - t0, 1))
    if not fails and n_rot and eps and eps > 0:
        t_count = t_base + n_rot * V.rotation_t_count(eps)
        toff = toffoli_count + t_count / 4
        out.update(status='PASS', rotation_eps=eps, toffoli_equivalent=toff, score=circuit.num_qubits * toff)
    else:
        out.update(status='FAIL' if fails else 'NO_ROT')
    print(json.dumps(out, indent=1))
    if a.out:
        json.dump(out, open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
