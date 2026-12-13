"""Run the supplied InvSqrt verifier with Windows spawn rather than fork.

The verifier's input domain, sample/seed schedule, phase tolerance and scoring
are unchanged. Only the execution of existing tasks is delegated to workers.
"""
import concurrent.futures
from functools import partial
import copyreg
from pathlib import Path
import kickmix
import multiprocessing as mp
import os
import sys
import types
import numpy as np

import cloudpickle
import verify_submission_invsqrt as verifier

worker_function = None
REFERENCE = verifier.reference_values


def cached_reference(spec, domain, cache_path):
    expected = reference_key(spec)
    cache = Path(cache_path) / expected
    if len(domain)!=spec.max_x or int(domain[0]) != 1 or int(domain[-1])!=spec.max_x:
        return REFERENCE(spec, domain)
    return tuple(np.load(cache / name, mmap_mode='r') for name in ('target.npy', 'tolerance.npy'))


def reference_key(spec):
    return f'{spec.max_x}-{spec.precision_bits}-{spec.beta.numerator}-{spec.beta.denominator}'


def prepare_cache(cache_path):
    spec = verifier.ProblemSpecInvSqrt.for_n_p(verifier.N_P)
    cache = Path(cache_path) / reference_key(spec)
    cache.mkdir(parents=True, exist_ok=True)
    files=tuple(cache / name for name in ('target.npy','tolerance.npy'))
    if (cache/'done').exists():
        return
    vals=tuple(np.lib.format.open_memmap(f, mode='w+', dtype=np.uint64, shape=(spec.max_x,)) for f in files)
    for lo in range(0,spec.max_x,65536):
        hi=min(lo+65536,spec.max_x)
        ref=REFERENCE(spec,np.arange(lo+1,hi+1,dtype=np.uint64))
        for out,row in zip(vals,ref):
            out[lo:hi]=row
    for out in vals:
        out.flush()
    (cache/'done').write_text('ok\n')


def restore_circuit(path):
    return kickmix.Circuit.from_file(path)


def restore_wires(ids):
    return kickmix.array([kickmix.q(i) for i in ids])


def closure_with(function, **changes):
    names = function.__code__.co_freevars
    assert changes.keys() <= set(names)
    values = [types.CellType(changes[name]) if name in changes else cell
              for name, cell in zip(names, function.__closure__)]
    return types.FunctionType(function.__code__, function.__globals__, function.__name__,
                              function.__defaults__, tuple(values))


def initialize(serialized, cache_path):
    global worker_function
    skeleton = cloudpickle.loads(serialized)
    spec = dict(zip(skeleton.__code__.co_freevars, skeleton.__closure__))['spec'].cell_contents
    domain = np.arange(1, spec.max_x + 1, dtype=np.uint64)
    target, tol = cached_reference(spec, domain, cache_path)
    worker_function = closure_with(skeleton, target=target, tol=tol)


def run_task(task):
    return worker_function(task)


def parallel(function, tasks, max_workers):
    workers = min(len(tasks), max_workers or (os.cpu_count() or 1))
    if workers <= 1:
        return [function(task) for task in tasks]
    path = str(Path(sys.argv[1]).resolve())
    copyreg.pickle(kickmix.Circuit, lambda circuit: (restore_circuit, (path,)))
    copyreg.pickle(kickmix.array, lambda array: (restore_wires, (tuple(q.id for q in array),)))
    payload = cloudpickle.dumps(closure_with(function, target=None, tol=None))
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=workers, mp_context=mp.get_context('spawn'),
        initializer=initialize, initargs=(payload, os.environ['INVSQRT_REFERENCE_CACHE']),
    ) as executor:
        return list(executor.map(run_task, tasks))


if __name__ == '__main__':
    mp.freeze_support()
    cache = os.environ.get('INVSQRT_REFERENCE_CACHE')
    if not cache:
        raise SystemExit('Set INVSQRT_REFERENCE_CACHE to a writable directory')
    if len(sys.argv) == 2 and sys.argv[1]=='--prepare-cache':
        prepare_cache(cache)
        raise SystemExit()
    verifier.reference_values = partial(cached_reference, cache_path=cache)
    verifier._run_parallel = parallel
    verifier.main()
