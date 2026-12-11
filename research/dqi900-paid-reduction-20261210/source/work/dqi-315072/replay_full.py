"""Paired Native regression and both pinned official salts for a complete DQI tape."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np

import folded_runtime as folded
import measure


BASE_SHA = "38057cd3f9098562563929083c862480065b545f0b838671bb94aeee75bad17f"
FIXED_SAMPLE_SEEDS = (202612070832, 202612070933)
FIXED_MEASUREMENT_SEED = 1230401


def matched(runtime, circuit, out):
    out.mkdir(parents=True, exist_ok=True)
    wires = measure.match_interface(circuit)
    tasks = [
        (str(i), sample, FIXED_MEASUREMENT_SEED) for i, sample in enumerate(FIXED_SAMPLE_SEEDS)
    ]
    original = measure.seed_pairs(BASE_SHA, "")
    for index in (299, 306):
        _, sample, seed = original[index]
        tasks.append((f"known-default-{index}", sample, seed))

    def compare(task):
        label, sample, seed = task
        sy, mask, phase = measure.ordinary(sample)
        result = measure.raw_batch(runtime, circuit, wires, sy, mask, phase, seed)
        return dict(label=label, sample_seed=str(sample), measurement_seed=str(seed), **result)

    measure.ordered(compare, tasks, min(4, len(tasks)), "same inputs and seeds", out / "paired.jsonl")


def official_both(runtime, circuit, sha, out, workers, salts, *, paid_limit=315_072,
                  comparison_sampling_sha=None):
    sampling_sha = comparison_sampling_sha or sha
    probe = np.tile(np.arange(4095, dtype=np.uint16), (256, 1))
    probe[-1, -1] = 4095
    expected = np.packbits(measure.official.to_bits(probe, 12), axis=1, bitorder="little")
    if not np.array_equal(expected, folded.PackedMask(probe, 12).words):
        raise ValueError("packed masks do not match the stock verifier bit order")
    del probe, expected
    circuit.reaction_depth = lambda: None
    pending_salts = sum(not (out / ("notebook.jsonl" if salt else "default.jsonl")).exists() for salt in salts)
    per_salt_workers = max(1, workers // max(1, pending_salts))
    def run(salt):
        label = "notebook" if salt else "default"
        spec = spec_from_file_location(f"dqi_official_{label}", measure.official.__file__)
        verifier = module_from_spec(spec)
        sys.modules[spec.name] = verifier
        spec.loader.exec_module(verifier)
        verifier._circuit_sha256 = lambda c: sampling_sha if c is circuit else None
        verifier.km = runtime
        verifier.to_bits = lambda values, degree: (folded.PackedMask(values, degree)
            if values.shape == (256, 4095) else measure.bits_low_memory(values, degree))
        rows = []

        def dispatch(callback, tasks, max_workers):
            if tasks != measure.seed_pairs(sampling_sha, salt):
                raise ValueError("official sample or measurement seeds differ")

            def one(task):
                start, sample, rng = task
                value, phase, paid, counts = callback(task)
                counts = {k: counts.get(k, 0) for k in ("CCX", "CCZ", "CSWAP")}
                return dict(start=start, sample_seed=str(sample), measurement_seed=str(rng),
                            value=value, phase=phase, paid=paid, counts=counts)

            nonlocal rows
            ledger = out / f"{label}.jsonl"
            pending = ledger.with_suffix(".jsonl.in-progress")
            earlier = ledger if ledger.exists() else pending
            rows = measure.read_lines(earlier) if earlier.exists() else []
            for row in rows:
                row["counts"] = {k: row["counts"].get(k, 0) for k in ("CCX", "CCZ", "CSWAP")}
            previous = [(r["start"], int(r["sample_seed"]), int(r["measurement_seed"])) for r in rows]
            if previous != tasks[:len(previous)]:
                raise ValueError("cached verifier batch seeds differ")
            if not ledger.exists():
                with ThreadPoolExecutor(max_workers=per_salt_workers) as group, pending.open("a", encoding="utf-8") as stream:
                    for row in group.map(one, tasks[len(rows):]):
                        rows.append(row)
                        stream.write(json.dumps(row, separators=(",", ":")) + "\n")
                        stream.flush()
                        if len(rows) % 16 == 0 or len(rows) == len(tasks):
                            print(f"official {label} {len(rows)} / {len(tasks)}", flush=True)
                pending.replace(ledger)
            return [(row["value"], row["phase"], row["paid"], row["counts"]) for row in rows]

        verifier._run_parallel = dispatch
        try:
            result = verifier.verify(circuit, measure.SPEC, salt=salt, max_workers=workers)
        except AssertionError as failure:
            result = dict(status="FAIL", diagnostic=str(failure))
        if len(rows) != 400:
            raise RuntimeError("incomplete official run")
        cases = len(rows) * 256
        paid = sum(row["paid"] for row in rows)
        report = dict(result, sha256=sha, salt=salt, shots=cases, width=circuit.num_qubits,
                      static_paid=circuit.counts.num_toffoli_like, mean_paid=paid / cases, paid_total=paid,
                      value_errors=sum(row["value"] for row in rows), phase_errors=sum(row["phase"] for row in rows))
        if comparison_sampling_sha is not None:
            report.update(circuit_sha256=sha, sampling_sha256=sampling_sha, validation="paired comparison")
        if paid_limit is not None:
            report["meets_paid_limit"] = paid <= cases * paid_limit
        measure.json_write(out / f"{label}.summary.json", report)
        print(label, json.dumps(report), flush=True)
        return report

    with ThreadPoolExecutor(max_workers=len(salts)) as group:
        reports = list(group.map(run, salts))
    measure.json_write(out / "official.json", reports)


def main(args):
    if version("kickmix") != "1.0.0" or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError("need the pinned official DQI verifier and KickMix 1.0.0")
    args.out.mkdir(parents=True, exist_ok=True)
    circuit = folded.FoldedCircuit(args.tape, args.sha256, args.layout)
    sha = args.sha256
    runtime = folded.FoldedRuntime(args.engine, circuit)
    measure.json_write(args.out / "run.json", dict(sha256=sha, width=circuit.num_qubits,
        instructions=len(circuit), static_paid=circuit.counts.num_toffoli_like,
        kickmix=version("kickmix"), verifier_sha256=measure.VERIFIER_SHA, engine_sha256=measure.sha(args.engine),
        full_sha_checked=True, native_slices=len(circuit.sections)))
    print("verified complete raw KMB", sha, len(circuit), circuit.num_qubits, flush=True)
    if not (args.out / "paired.jsonl").exists():
        matched(runtime, circuit, args.out)
    if args.official:
        if args.fast_classical:
            fast = folded.FoldedRuntime(args.engine, circuit, scored_only=True)
            check_dir = args.out / "fast-check"
            witness = check_dir / "witness.json"
            tag = dict(sha256=sha, engine_sha256=measure.sha(args.engine))
            if not witness.is_file() or json.loads(witness.read_text(encoding="utf-8")) != tag:
                matched(fast, circuit, check_dir)
            original = measure.read_lines(args.out / "paired.jsonl")
            accelerated = measure.read_lines(check_dir / "paired.jsonl")
            for before, after in zip(original, accelerated, strict=True):
                for key in ("paid", "value_bits", "error_bits", "raw_phase_bits", "input_sha256", "mask", "ancilla"):
                    if before[key] != after[key]:
                        raise ValueError(f"classical counting shortcut changed {key}")
                for key in ("CCX", "CCZ", "CSWAP", "HMR"):
                    if before["counts"].get(key, 0) != after["counts"].get(key, 0):
                        raise ValueError(f"classical counting shortcut changed {key} count")
            measure.json_write(witness, tag)
            runtime = fast
        official_both(runtime, circuit, sha, args.out, args.workers, ("", "notebook-verification"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tape", type=Path)
    parser.add_argument("sha256")
    parser.add_argument("layout", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--engine", type=Path, default=Path(__file__).with_name("native_gray.dll"))
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--official", action="store_true")
    parser.add_argument("--fast-classical", action="store_true")
    main(parser.parse_args())
