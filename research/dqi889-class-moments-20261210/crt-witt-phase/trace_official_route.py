"""Trace the classical dispatcher for official restoration failures."""
import argparse
from contextlib import contextmanager
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

SOURCE = Path(__file__).resolve().parents[1] / 'source'
sys.path[:0] = [str(SOURCE), str(SOURCE / 'runtime')]
from divisor_fraction_replay import DISPATCH, DLL, ROUTER_SHA, extract_router
from measure import Runtime, TapeShape, WEIGHTS, bits_low_memory, json_write, km, match_interface, ordinary, unpack_hex


@contextmanager
def selector_file(path, output):
    shape = TapeShape(path)
    if len(shape) == DISPATCH:
        yield path, shape
        return
    with TemporaryDirectory(prefix='dqi-restore-router-',dir=output.parent) as scratch:
        prefix = Path(scratch)/'router.kmb.zst'
        extract_router(path,prefix)
        yield prefix, TapeShape(prefix)


def trace_cases(path, selector, batches):
    q = match_interface(selector)[0]
    flags = (217934,217917,217918)
    b = km.array([km.b(i) for i in range(49140)] + [km.b(i) for i in flags])
    records = []
    with Runtime(DLL,path,selector,ROUTER_SHA) as engine:
        for batch_path in batches:
            for line in batch_path.read_text(encoding='utf-8').splitlines():
                batch = json.loads(line)
                if not batch['value']:
                    continue
                sample = int(batch['sample_seed'])
                seed = int(batch['measurement_seed'])
                sy, mask, expected = ordinary(sample)
                weights = np.random.default_rng(sample).choice(36,size=256,p=WEIGHTS)
                sim = engine.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=seed)
                sim.use_same_registers_as(selector)
                sim.write_across_shots(q,bits_low_memory(sy,12))
                sim.write_across_shots(b,np.pad(bits_low_memory(mask,12),((0,3),(0,0))))
                sim.do(selector)
                bits = sim.read_across_shots(b)[-3:,:]
                for lane in np.flatnonzero(unpack_hex(batch['value_bits'])):
                    records.append(dict(source=batch_path.name,start=batch['start'],lane=int(lane),
                                        weight=int(weights[lane]),sample_seed=str(sample),measurement_seed=str(seed),
                                        short=bool(bits[0,lane]),normal=bool(bits[1,lane]),other=bool(bits[2,lane]),
                                        syndrome=batch['syndrome'],ancilla=batch['ancilla'],mask=batch['mask'],
                                        expected_phase=bool(expected[lane])))
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('selector', type=Path,help='pinned selector prefix or unmodified parent KMB')
    p.add_argument('output', type=Path)
    p.add_argument('batches', type=Path, nargs='+')
    args = p.parse_args()
    with selector_file(args.selector,args.output) as (path,shape):
        records = trace_cases(path,shape,args.batches)
    json_write(args.output,records)
    print(records,flush=True)


if __name__ == '__main__':
    main()
