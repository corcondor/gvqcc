"""Run the pinned public verifier with memory-mapped reference values and checkpoints."""

import argparse
from dataclasses import replace
from hashlib import sha256
import json
import multiprocessing
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from circuit import PATH_DIR

TASK = None


class Ready(Exception):
    """A worker has initialized the public verifier's chunk function."""


def prepare(options):
    sys.path.insert(0, str(PATH_DIR))
    import verify_submission_invsqrt as official

    spec = official.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=options.shots)
    if options.max_x is not None:
        spec = replace(spec, max_x=options.max_x)
    circuit = official.km.Circuit.from_file(str(options.circuit))
    return official, circuit, spec


def run(official, circuit, spec, options, salt):
    return official.verify(circuit, spec, salt=salt,
                           batch_size=options.batch_size, max_workers=options.workers)


def write_reference(official, spec, filename):
    """Compute the same reference elementwise, limiting transient Python lists."""
    array = np.lib.format.open_memmap(filename, mode="w+", dtype=np.uint64,
                                     shape=(2, spec.max_x))
    block = 32_768
    for first in range(0, spec.max_x, block):
        last = min(first + block, spec.max_x)
        xs = np.arange(first + 1, last + 1, dtype=np.uint64)
        array[0, first:last], array[1, first:last] = official.reference_values(spec, xs)
    array.flush()


def use_reference(official, expected_spec, filename):
    array = np.load(filename, mmap_mode="r")
    assert array.dtype == np.uint64 and array.shape == (2, expected_spec.max_x)

    def reference(spec, xs):
        assert spec == expected_spec and xs.dtype == np.uint64 and len(xs) == spec.max_x
        assert xs[0] == 1 and xs[-1] == spec.max_x and np.all(xs[1:] - xs[:-1] == 1)
        return array[0], array[1]

    official.reference_values = reference


def initialize(options, reference_path):
    global TASK
    official, circuit, spec = prepare(options)
    use_reference(official, spec, reference_path)

    def retain(fn, _tasks, _workers):
        global TASK
        TASK = fn
        raise Ready

    original = official._run_parallel
    official._run_parallel = retain
    try:
        run(official, circuit, spec, options, "")
    except Ready:
        assert TASK is not None
    finally:
        official._run_parallel = original


def work(task):
    return TASK(task)


def dispatch(pool, tasks, checkpoint, metadata):
    old = []
    if checkpoint.exists():
        # read through the last complete JSON line. A stopped worker cannot
        # provide a chunk whose official checks have not returned.
        raw = checkpoint.read_bytes()
        lines = raw.splitlines(keepends=True)
        if lines and not lines[-1].endswith(b"\n"):
            lines.pop()
            checkpoint.write_bytes(b"".join(lines))
        if lines:
            assert json.loads(lines[0]) == metadata, checkpoint
        for line in lines[1:]:
            task, result = json.loads(line)
            assert task == list(tasks[len(old)])
            old.append((result[0], tuple(result[1]), *result[2:]))
    start = perf_counter()
    cached = len(old)
    with checkpoint.open("a", encoding="utf-8", newline="\n") as log:
        if log.tell() == 0:
            log.write(json.dumps(metadata) + "\n")
            log.flush()
        remaining = tasks[cached:]
        for task,result in zip(remaining, pool.imap(work, remaining, chunksize=1), strict=True):
            log.write(json.dumps([task,result]) + "\n")
            log.flush()
            old.append(result)
            if len(old) % 32 == 0 or len(old) == len(tasks):
                elapsed = perf_counter() - start
                print(f'{metadata["salt"] or "default"} {len(old)}/{len(tasks)} chunks, '
                      f'{elapsed:.1f}s', file=sys.stderr, flush=True)
    assert len(old) == len(tasks)
    return old


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("circuit", type=Path)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--workers", type=int, default=7)
    cli.add_argument("--tasks-per-worker", type=int, default=12)
    cli.add_argument("--batch-size", type=int, default=5376)
    cli.add_argument("--shots", type=int, default=64)
    cli.add_argument("--max-x", type=int)
    cli.add_argument("--only", choices=("default","notebook"))
    args = cli.parse_args()
    args.circuit = args.circuit.resolve()
    directory = args.directory.resolve()
    directory.mkdir(parents=True, exist_ok=True)

    official, circuit, spec = prepare(args)
    path = directory / "reference.npy"
    # Built once per invocation before spawning workers.
    write_reference(official, spec, path)
    use_reference(official, spec, path)

    context = multiprocessing.get_context("spawn")
    meta = dict(circuit=sha256(args.circuit.read_bytes()).hexdigest(),
                verifier=sha256(Path(official.__file__).read_bytes()).hexdigest(),
                max_x=spec.max_x, shots=spec.shots_per_x, batch=args.batch_size)
    original = official._run_parallel
    try:
        with context.Pool(processes=args.workers, initializer=initialize, initargs=(args,path),
                          maxtasksperchild=args.tasks_per_worker) as pool:
            for salt in ("", "notebook"):
                name = salt or "default"
                if args.only and name != args.only:
                    continue
                checkpoint = directory / f"{name}-chunks.jsonl"
                official._run_parallel = lambda _, tasks, __: dispatch(
                    pool, tasks, checkpoint, dict(meta, salt=salt))
                result = run(official, circuit, spec, args, salt)
                (directory / f"{name}{args.shots}.json").write_bytes(
                    (json.dumps(result, indent=2) + "\n").encode("utf-8"))
                print(name, json.dumps(result), flush=True)
    finally:
        official._run_parallel = original


if __name__ == "__main__":
    main()
