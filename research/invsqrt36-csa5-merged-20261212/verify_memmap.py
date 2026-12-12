"""Run the unmodified public InvSqrt verifier with spawn workers."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json
import multiprocessing
from pathlib import Path
import sys
from time import perf_counter

_RUN_CHUNK = None


class WorkerReady(Exception):
    """Stop the setup verification after saving its exact chunk closure."""


def prepare(options):
    sys.path.insert(0, options.toolchain)
    import verify_submission_invsqrt as official
    from memref import bind
    bind(official)

    spec = official.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=options.shots)
    if options.max_x is not None:
        spec = replace(spec, max_x=options.max_x)
    circuit = official.km.Circuit.from_file(options.circuit)
    return official, circuit, spec


def run(official, circuit, spec, options):
    return official.verify(circuit, spec, salt=options.salt,
                           batch_size=options.batch_size, max_workers=options.workers)


def initialize(options):
    global _RUN_CHUNK
    official, circuit, spec = prepare(options)

    def retain(chunk, _tasks, _workers):
        global _RUN_CHUNK
        _RUN_CHUNK = chunk
        raise WorkerReady

    original = official._run_parallel
    official._run_parallel = retain
    try:
        run(official, circuit, spec, options)
    except WorkerReady:
        pass
    finally:
        official._run_parallel = original
    if _RUN_CHUNK is None:
        raise RuntimeError("Public verifier did not provide a chunk worker")


def work(task):
    return _RUN_CHUNK(task)


def parallel(options, tasks, workers):
    start = perf_counter()
    output = []
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks)), mp_context=ctx,
                             initializer=initialize, initargs=(options,)) as pool:
        for i, result in enumerate(pool.map(work, tasks), start=1):
            output.append(result)
            if i % 32 == 0 or i == len(tasks):
                elapsed = perf_counter() - start
                print(f"{i}/{len(tasks)} chunks, {elapsed:.1f}s", file=sys.stderr, flush=True)
    return output


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("circuit", type=lambda p: str(Path(p).resolve()))
    cli.add_argument("receipt", type=Path)
    default = Path(__file__).resolve().parent / "../invsqrt36-conditional-arithmetic-20261212"
    cli.add_argument("--toolchain", type=lambda p: str(Path(p).resolve()), default=str(default.resolve()))
    cli.add_argument("--salt", default="", choices=("", "notebook"))
    cli.add_argument("--shots", type=int, default=64)
    cli.add_argument("--batch-size", type=int, default=5376)
    cli.add_argument("--workers", type=int, default=8)
    cli.add_argument("--max-x", type=int)
    args = cli.parse_args()

    official, circuit, spec = prepare(args)
    if args.workers > 1:
        official._run_parallel = lambda _fn, tasks, workers: parallel(args, tasks, workers)
    result = run(official, circuit, spec, args)
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

