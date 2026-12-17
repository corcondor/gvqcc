"""(p14203 copy, parameterized: circuit path, output dir, salts "" and "notebook-verification")
Windows spawn-compatible 64-shot x 3,133,452-input dual-salt certification
using the UNMODIFIED official verifier `verifiers/invsqrt/verify_submission_invsqrt.py`
with exact same `BATCH_SIZE = 5376` and seed/chunk schedule as `bundle_1420_5000/scripts/certify_1420_5000.py`.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import os
import multiprocessing as mp
import sys
import time
from pathlib import Path

import kickmix as km
import numpy as np

VERIFIER_DIR = Path(os.environ.get("INV_SQRT_VERIFIER_DIR", "C:/Users/81808/.openclaw/gvqcc/verifiers/invsqrt")).resolve()
sys.path.insert(0, str(VERIFIER_DIR))
import verify_submission_invsqrt as official

CIRCUIT_PATH = None
OUT_DIR = None

BATCH_SIZE = 5376
SHOTS = 64
WORKERS = 8

# Worker globals (initialized once per worker process via initializer!)
G_CIRCUIT = None
G_SPEC = None
G_X_REG = None
G_SCRATCH = None
G_TARGET = None
G_TOL = None


def _init_worker(circuit_path_str: str):
    global G_CIRCUIT, G_SPEC, G_X_REG, G_SCRATCH, G_TARGET, G_TOL
    if str(VERIFIER_DIR) not in sys.path:
        sys.path.insert(0, str(VERIFIER_DIR))
    G_CIRCUIT = km.Circuit.from_file(circuit_path_str)
    G_SPEC = official.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=SHOTS)
    G_X_REG, G_SCRATCH = official.validate_registers(G_CIRCUIT, G_SPEC)
    G_TARGET, G_TOL = official.reference_values(G_SPEC, np.arange(1, G_SPEC.max_x + 1, dtype=np.uint64))


def _worker_chunk(task):
    chunk_start, chunk_stop, sim_seed = task
    sim = km.Simulator(
        batch_size=BATCH_SIZE,
        debug_print=False,
        counting_operations=True,
        seed=sim_seed,
    )
    min_margin = 1 << 64
    worst = (-1.0, 0)
    for start in range(chunk_start, chunk_stop, BATCH_SIZE):
        xs = official.sample_shots(G_SPEC, start, start + BATCH_SIZE)
        sim.clear_for_shot()
        sim.write_across_shots(G_X_REG, official.to_bits(xs, G_SPEC.width))
        sim.do(G_CIRCUIT)

        if not np.array_equal(official.from_bits(sim.read_across_shots(G_X_REG)), xs):
            raise AssertionError("x was not restored.")
        if len(G_SCRATCH):
            dirty = sim.read_across_shots(G_SCRATCH).any(axis=1)
            if dirty.any():
                raise AssertionError(
                    f"Scratch qubit {G_SCRATCH[int(np.argmax(dirty))]} did not return to |0>."
                )

        theta = np.array(
            [official.half_turns_to_units(sim.read_shot_phase(i)) for i in range(BATCH_SIZE)],
            dtype=np.uint64,
        )
        allowed = G_TOL[xs - np.uint64(1)]
        error = (theta - G_TARGET[xs - np.uint64(1)]).view(np.int64)
        used = np.abs(error).view(np.uint64)
        bad = np.flatnonzero(used > allowed)
        if len(bad):
            i = int(bad[0])
            raise AssertionError(
                f"x={xs[i]}: phase error {error[i] / 2**64:.3e} turns exceeds tolerance {allowed[i] / 2**64:.3e}."
            )
        ratio = np.divide(used, allowed, out=np.zeros(BATCH_SIZE), where=allowed > 0)
        min_margin = min(min_margin, int((allowed - used).min()))
        rmax = float(ratio.max())
        worst = max(worst, (rmax, -int(xs[ratio == rmax].min())))

    stats = sim.operation_statistics()
    return (
        min_margin,
        worst,
        int(stats.num_toffoli_like),
        int(stats.num_t_like),
        int(stats.num_z_pow(min_clifford_hierarchy_level=4)),
    )


def run_salt(salt_arg: str, pool):
    salt = "" if salt_arg == "default" else salt_arg
    name = salt or "default"
    assert salt in ("", "notebook-verification"), salt

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    circuit = km.Circuit.from_file(str(CIRCUIT_PATH))
    spec = official.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=SHOTS)
    circuit_hash = official._circuit_sha256(circuit)
    file_hash = hashlib.sha256(CIRCUIT_PATH.read_bytes()).hexdigest()
    assert circuit_hash == file_hash
    verifier_hash = hashlib.sha256(Path(official.__file__).read_bytes()).hexdigest()

    num_shots = spec.num_shots
    assert num_shots % BATCH_SIZE == 0
    chunk_shots = official.BATCHES_PER_CHUNK * BATCH_SIZE
    starts = list(range(0, num_shots, chunk_shots))
    base_seed = official._initial_seed(circuit_hash, salt)
    seeds = (
        np.random.SeedSequence(base_seed, pool_size=8)
        .generate_state(4 * len(starts), dtype=np.uint64)
        .reshape(-1, 4)
    )
    all_tasks = [
        (s, min(s + chunk_shots, num_shots), int.from_bytes(seeds[i], "little"))
        for i, s in enumerate(starts)
    ]

    ckpt = OUT_DIR / f"{name}-chunks.jsonl"
    done_map = {}
    if ckpt.exists():
        lines = ckpt.read_text(encoding="utf-8").splitlines()
        if lines:
            hdr = json.loads(lines[0])
            if hdr.get("circuit") == circuit_hash and hdr.get("shots") == SHOTS and hdr.get("salt") == salt:
                for ln in lines[1:]:
                    if ln.strip():
                        tk, rs = json.loads(ln)
                        done_map[tuple(tk)] = (rs[0], tuple(rs[1]), rs[2], rs[3], rs[4])
    print(f"[{name}] Starting with {len(done_map)}/{len(all_tasks)} chunks done (circuit {circuit_hash[:16]}...)", flush=True)

    pending = [t for t in all_tasks if t not in done_map]
    t_salt = time.perf_counter()
    if pending:
        mode = "a" if done_map else "w"
        with ckpt.open(mode, encoding="utf-8", newline="\n") as log:
            if not done_map:
                meta = dict(
                    circuit=circuit_hash,
                    verifier=verifier_hash,
                    max_x=spec.max_x,
                    shots=SHOTS,
                    batch=BATCH_SIZE,
                    salt=salt,
                )
                log.write(json.dumps(meta) + "\n")
                log.flush()
            for idx, (task, res) in enumerate(
                zip(pending, pool.imap(_worker_chunk, pending, chunksize=1), strict=True), start=1
            ):
                done_map[task] = res
                log.write(json.dumps([list(task), [res[0], list(res[1]), res[2], res[3], res[4]]]) + "\n")
                if idx % 32 == 0 or idx == len(pending):
                    log.flush()
                    el = time.perf_counter() - t_salt
                    eta = el * (len(pending) - idx) / idx
                    print(
                        f"[{name}] +{idx}/{len(pending)} chunks (total {len(done_map)}/{len(all_tasks)}, "
                        f"{el:.1f}s elapsed, ETA {eta:.1f}s)",
                        flush=True,
                    )

    results = [done_map[t] for t in all_tasks]
    min_margin = min(r[0] for r in results)
    worst = max(r[1] for r in results)
    toffoli_count = sum(r[2] for r in results) / num_shots
    t_base = sum(r[3] for r in results) / num_shots
    n_rot = sum(r[4] for r in results) / num_shots
    eps = math.pi * min_margin / 2**64 / n_rot
    t_count = t_base + n_rot * official.rotation_t_count(eps)
    toffolis = toffoli_count + t_count / official.T_PER_TOFFOLI
    summary = {
        "status": "PASS",
        "salt": name,
        "score": circuit.num_qubits * toffolis,
        "toffoli_equivalent": toffolis,
        "toffoli_count": toffoli_count,
        "max_toffoli_count": circuit.operation_statistics().num_toffoli_like,
        "t_count": t_base,
        "rotation_count": n_rot,
        "rotation_eps": eps,
        "num_qubits": circuit.num_qubits,
        "reaction_depth": circuit.reaction_depth(),
        "num_ops": len(circuit),
        "verified_shots": num_shots,
        "worst_error_over_tolerance": worst[0],
        "worst_x": -worst[1],
        "circuit_sha256": circuit_hash,
        "verifier_sha256": verifier_hash,
    }
    (OUT_DIR / f"{name}64.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[{name} 64-SHOT PASS] {json.dumps(summary)}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kmb")
    ap.add_argument("--out", required=True)
    ap.add_argument("--salt", choices=["default", "notebook-verification", "both"], default="both")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    CIRCUIT_PATH = Path(args.kmb).resolve()
    OUT_DIR = Path(args.out).resolve()
    ctx = mp.get_context("spawn")
    t_init = time.perf_counter()
    with ctx.Pool(processes=args.workers, initializer=_init_worker, initargs=(str(CIRCUIT_PATH),)) as pool:
        print(f"Worker pool ({args.workers} spawn workers) ready in {time.perf_counter() - t_init:.1f}s", flush=True)
        if args.salt in ("default", "both"):
            run_salt("default", pool)
        if args.salt in ("notebook-verification", "both"):
            run_salt("notebook-verification", pool)
