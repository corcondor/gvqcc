"""Classify stored ordinary-route failures using the pinned quadratic charts."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / 'source' / 'runtime'))
from measure import LANES, SPEC, TABLES, WEIGHTS, bits_low_memory, json_write, ordinary, sha


def fixture(row):
    seed, lane = int(row['sample_seed']), row['lane']
    syndromes, masks, phases = ordinary(seed)
    rng = np.random.default_rng(seed)
    weights = rng.choice(len(WEIGHTS),size=LANES,p=WEIGHTS)
    sampled_masks = rng.integers(0,TABLES.order,size=(LANES,SPEC.m),endpoint=True,dtype=np.int64)
    if not np.array_equal(masks,sampled_masks) or not weights[lane]:
        raise ValueError('invalid stored witness')
    for shot in np.flatnonzero(weights):
        points = rng.choice(SPEC.m,size=weights[shot],replace=False)
        values = rng.integers(1,TABLES.order,size=weights[shot],endpoint=True,dtype=np.int64)
        if shot == lane:
            break
    roots = TABLES.antilog[points]
    rebuilt = np.bitwise_xor.reduce(TABLES.antilog[
        (TABLES.log[values] + np.arange(1,71)[:,None]*points)%TABLES.order],axis=1)
    if not np.array_equal(rebuilt,syndromes[lane]):
        raise ValueError('fixture did not reconstruct its syndrome')
    phase = sum(int(v).bit_count() for v in values & masks[lane,points]) % 2 == 1
    if phase != bool(phases[lane]):
        raise ValueError('fixture did not reconstruct its phase')
    raw = np.concatenate((bits_low_memory(syndromes[lane:lane+1],12),
                          bits_low_memory(masks[lane:lane+1],12))).view(np.uint8).tobytes()
    return raw, roots.astype(int).tolist(), values.astype(int).tolist(), phase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference',type=Path)
    parser.add_argument('witnesses',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location('quadratic_chart_reference',args.reference)
    reference = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    args.output.mkdir(parents=True,exist_ok=True)
    results = []
    for row in json.loads(args.witnesses.read_text(encoding='utf-8')):
        raw, roots, values, phase = fixture(row)
        case = args.output / f"witness-{row['lane']}.bin"
        case.write_bytes(raw)
        classification = reference.classify(roots,values,include_polynomials=True)
        results.append(dict(lane=row['lane'],sample_seed=row['sample_seed'],phase=phase,
                            fixture_sha256=sha(case),roots=roots,amplitudes=values,**classification))
        print(row['lane'],classification['finite'],classification['half'],flush=True)
    json_write(args.output/'chart-reference.json',dict(reference_sha256=sha(args.reference),cases=results))


if __name__ == '__main__':
    main()
