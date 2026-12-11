"""Use the stock verifier, coalescing identical x repetitions in a deterministic KMB."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import time

import kickmix as km


VERIFIER_SHA256 = "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a"
DETERMINISTIC = {
    "APPEND_TO_REGISTER", "REGISTER", "X", "CX", "CCX", "SWAP", "CSWAP",
    "Z", "CZ", "CCZ", "NEG", "Z_POW",
}


def load_verifier(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == VERIFIER_SHA256
    spec = importlib.util.spec_from_file_location("verify_submission_invsqrt", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier", type=Path)
    parser.add_argument("circuit", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--salt", choices=("", "notebook-verification"), default="")
    parser.add_argument("--batch-size", type=int, default=6132)
    args = parser.parse_args()
    v = load_verifier(args.verifier)
    c = km.Circuit.from_file(str(args.circuit))
    for line in str(c).splitlines():
        if line:
            assert line.split()[0] in DETERMINISTIC and " if " not in line, line

    spec = v.ProblemSpecInvSqrt.for_n_p(10)
    assert spec.shots_per_x == 64 and spec.max_x % args.batch_size == 0
    # The official sequence repeats in order with period max_x. Each chunk
    # has precisely one period. The operation whitelist guarantees that
    # registers, phase and operation counts are independent of the RNG seed.
    v.BATCHES_PER_CHUNK = spec.max_x // args.batch_size
    physical_shots = 0

    def run_period(fn, tasks, _max_workers):
        nonlocal physical_shots
        assert len(tasks) == spec.shots_per_x
        assert [(start, stop) for start, stop, _ in tasks] == [
            (i * spec.max_x, (i + 1) * spec.max_x) for i in range(spec.shots_per_x)
        ]
        check = fn(tasks[0])
        physical_shots = spec.max_x
        return [check] * len(tasks)

    v._run_parallel = run_period
    start = time.monotonic()
    result = v.verify(c, spec, batch_size=args.batch_size, salt=args.salt, max_workers=1)
    assert result["circuit_sha256"] == hashlib.sha256(args.circuit.read_bytes()).hexdigest()
    result.update(physical_shots=physical_shots, equivalent_shots=result["verified_shots"],
                  salt=args.salt or "default", repeats_per_input=spec.shots_per_x,
                  deterministic_repetition_coalesced=True, verifier_sha256=VERIFIER_SHA256,
                  elapsed_seconds=time.monotonic() - start)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
