"""Replay official restoration failures and rebuild the full 900-qubit DQI circuit."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np

from transfer_command_reduction import (
    DELTA_HASH, GUARD, GUARD_DELTA_HASH, TARGET, compact, merge_transfer, patched_circuit,
    read_delta, remote, verified_delta,
)
from compact_charts import (
    FAST, PARENT, PARENT_FILE, Builder, FoldedRuntime, measure, read_parent, tape_digest,
)


BASELINE = 'db322b23f47c4f4fd10dbfbd3366166e64df4407da7a1c0d55a7d860e9f265a6'
OFFICIAL = Path('outputs/GVQCC_900Q_6c58_guarded_official')
OLD_OFFICIAL = Path('../referenced-chatgpt-conversation-this-is-an/work/fda-paid/compact659-selected')


class CapturedBatch:
    def __init__(self, runtime):
        self.runtime = runtime

    def Simulator(self, **kwargs):
        self.sim = self.runtime.Simulator(**kwargs)
        return self.sim


def failing_cases(path, sha, *, outcome='value'):
    cases = []
    for label, salt in zip(('default','notebook'), measure.SALTS, strict=True):
        rows = measure.read_lines(path/(label+'.jsonl'))
        expected = measure.seed_pairs(sha,salt)
        actual = [(r['start'],int(r['sample_seed']),int(r['measurement_seed'])) for r in rows]
        if actual != expected:
            raise ValueError('The official input schedule does not match '+sha[:8])
        for r in rows:
            if r['value'] or (outcome == 'all' and r['phase']):
                cases.append(dict(salt=salt, **r))
    return cases


def native_cases(circuit, cases, workers, *, engine=FAST, fused=True, scored_only=True):
    runtime = FoldedRuntime(engine,circuit,scored_only=scored_only,fuse_gray=fused,extra_seams=fused)
    syndrome, mask, scratch = measure.official.validate_registers(circuit,measure.SPEC)
    interface = measure.km.array(syndrome), measure.km.array(mask), scratch
    def run(row):
        sample, seed = int(row['sample_seed']), int(row['measurement_seed'])
        saved = CapturedBatch(runtime)
        result = measure.raw_batch(saved,circuit,interface,*measure.ordinary(sample),seed,capture_state=True)
        sim = saved.sim
        qids, loaded = sim.inputs[measure.km.q]
        expected = np.zeros_like(sim.q)
        expected[qids] = loaded
        change = np.unpackbits(sim.q ^ expected,axis=1,bitorder='little')
        bad_lanes = np.flatnonzero(change.any(axis=0))
        changed = [[int(lane),np.flatnonzero(change[:,lane]).tolist()] for lane in bad_lanes]
        if len(changed) != result['value']:
            raise ValueError('The full output disagrees with the verifier restoration count')
        return dict(salt=row['salt'],start=row['start'],sample_seed=sample,measurement_seed=seed,
                    changed=changed,**result)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(run,cases))


def originals(parent):
    builder = Builder(read_parent(parent))
    original = builder.circuit((0,-1),(4096,4096))
    if tape_digest(original,builder.tape) != PARENT:
        raise ValueError('The common 7c92559a full circuit did not reproduce')
    phase_bytes = remote('deltas/GVQCC_900Q_guarded_projection_17_delta.zip')
    phase, guarded = read_delta(phase_bytes,GUARD_DELTA_HASH,GUARD)
    return builder, original, phase, guarded


def diagnose(args):
    cases = failing_cases(OFFICIAL,BASELINE,outcome='all')
    inherited = failing_cases(OLD_OFFICIAL,PARENT,outcome='all')
    builder, original, phase, guarded = originals(args.parent)
    no_transport = verified_delta(builder,original,phase,guarded)
    repaired = native_cases(no_transport,cases+inherited,args.workers)
    result = dict(original_sha256=BASELINE,counterfactual_sha256=GUARD,official_batches=cases,inherited_batches=inherited,
                  revert_transfer=repaired)
    measure.json_write(args.output,result)
    print('Same official inputs with the transfer removed',len(cases)*256,
          sum(t['value'] for t in repaired[:len(cases)]),sum(t['phase'] for t in repaired[:len(cases)]),flush=True)
    print('Inherited restoration failures',[(r['salt'],r['start'],[(lane,len(wires)) for lane,wires in r['changed']])
                                            for r in repaired[len(cases):]],flush=True)


def reproduce(args):
    from repair_restoration import ENGINE, gray_sections

    with args.output.open(encoding='utf-8') as handle:
        result = json.load(handle)
    if result['original_sha256'] != BASELINE or result['counterfactual_sha256'] != GUARD:
        raise ValueError('The diagnosis receipt uses a different circuit')
    cases = failing_cases(OFFICIAL, BASELINE, outcome='all')
    repro = list(zip(cases, result['revert_transfer'][:len(cases)], strict=True))
    if args.witness_only:
        witnessed = set()
        selected = []
        for row, corrected in repro:
            kind = (row['salt'], bool(row['value']), bool(corrected['value']), bool(row['phase']))
            if kind not in witnessed:
                selected.append(row)
                witnessed.add(kind)
    else:
        selected = cases

    builder, original, phase, guarded = originals(args.parent)
    data = remote('deltas/GVQCC_900Q_exact_transport_delta.zip')
    _, transport = read_delta(data,DELTA_HASH,TARGET)
    combined = merge_transfer(builder,original,transport,guarded)
    unchanged = patched_circuit(builder,original,combined,phase['classical_bits'])
    circuit, _ = compact(builder, unchanged)
    circuit = gray_sections(circuit, builder.tape)
    if tape_digest(circuit, builder.tape) != BASELINE:
        raise ValueError('Could not reproduce the exact db322b23 KMB')
    observed = native_cases(circuit,selected,args.workers,engine=ENGINE)
    differences = []
    for row, recorded in zip(observed,selected,strict=True):
        delta = {k: [recorded[k], row[k]] for k in ('value','phase','paid') if row[k] != recorded[k]}
        if delta:
            differences.append(dict(salt=row['salt'], start=row['start'], differences=delta))
    result['reproduced_db322b23'] = dict(sha256=BASELINE,witnesses=observed,differences=differences)
    measure.json_write(args.output,result)
    if differences:
        raise ValueError(f'Native replay differs from the recorded official batches: {differences[:3]}')
    print('Reproduced official outcomes',sum(r['value'] for r in observed),sum(r['phase'] for r in observed),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent',type=Path,default=PARENT_FILE)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--reproduce',action='store_true')
    parser.add_argument('--witness-only',action='store_true')
    args = parser.parse_args()
    if version('kickmix') != '1.0.0' or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError('Unexpected KickMix or DQI verifier')
    (reproduce if args.reproduce else diagnose)(args)


if __name__ == '__main__':
    main()
