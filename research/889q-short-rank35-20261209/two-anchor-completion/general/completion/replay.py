"""Check CPU completion and real KMB fragments with the pinned DQI sampler."""
import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys

import kickmix as km
import numpy as np

VERIFIER = 'f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'
REFERENCE = 'f8108a0ef6f740587aa88ce6686424d97cf28399a8fa4a74080d778c697579f6'
ANCHORS = (127, 3125)
SALTS = ('', 'notebook-verification')
LANES = 256


def sha(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def load_verifier(path):
    if sha(path) != VERIFIER:
        raise ValueError('Unexpected official sampler version')
    module_spec = importlib.util.spec_from_file_location('verify_submission_dqi', path)
    native = importlib.util.module_from_spec(module_spec)
    sys.modules[module_spec.name] = native
    module_spec.loader.exec_module(native)
    return native


def field_product(tables, a, b):
    a, b = np.asarray(a), np.asarray(b)
    value = tables.antilog[(tables.log[a] + tables.log[b]) % 4095]
    return np.where((a != 0) & (b != 0), value, 0)


def seeds(spec, official, salt, pin):
    root = official._initial_seed(pin, salt)
    return np.random.SeedSequence(root, pool_size=8).generate_state(
        (spec.num_shots // LANES) * 8, dtype=np.uint64).reshape(-1, 2, 4)


def read_circuit(directory, member, width):
    path = directory / (member + '.kmb')
    circuit = km.Circuit.from_file(path, format='kmb')
    if circuit.num_qubits != width:
        raise ValueError(f'Wrong width for {member}')
    return circuit, {'sha256': sha(path), 'qubits': width, 'gates': len(circuit),
                     'paid_static': int(circuit.operation_statistics().num_toffoli_like), 'executed_paid': 0}


def replay(official, circuit, words, seed):
    measured = km.Simulator(batch_size=LANES, counting_operations=True, seed=seed)
    wires = km.array([km.q(i) for i in range(circuit.num_qubits)])
    measured.use_same_registers_as(circuit)
    measured.write_across_shots(wires[:words.shape[1] * 12], official.to_bits(words, 12))
    measured.do(circuit)
    return (measured.read_across_shots(wires), measured.read_phase_flipped_across_shots(),
            int(measured.operation_statistics().num_toffoli_like))


def verify_replay(official, circuit, result, words, expected, seed):
    actual, phase, paid = replay(official, circuit, words, seed)
    reference = official.to_bits(expected, 12)
    result['value_mismatches'] += int(np.any(actual[:len(reference)] != reference, axis=0).sum())
    result['ancilla_mismatches'] += int(np.any(actual[len(reference):], axis=0).sum())
    result['phase_mismatches'] += int(phase.sum())
    result['executed_paid'] += paid


def check_determinants(official, tables, circuits):
    results = {name: {'value_mismatches': 0, 'phase_mismatches': 0, 'ancilla_mismatches': 0, 'executed_paid': 0}
               for name in ('projective', 'normalised')}
    rng = np.random.default_rng(4367)
    for group, determinant in enumerate(np.arange(4096, dtype='<u2').reshape(-1, LANES)):
        words = np.zeros((LANES, 6), dtype='<u2')
        words[:, 0] = 1
        words[:, 3] = determinant
        words[:, 4:] = rng.integers(0, 4096, size=(LANES, 2), dtype='<u2')
        r, s = words[:, 4:].T
        nonzero = determinant != 0
        inverse = tables.antilog[(4095 - tables.log[determinant]) % 4095]
        for name, x, y in [('projective', field_product(tables, determinant, r), s),
                           ('normalised', np.where(nonzero, r, 0),
                            np.where(nonzero, field_product(tables, inverse, s), 0))]:
            expected = np.column_stack((words, determinant, x, y)).astype('<u2')
            verify_replay(official, circuits[name][0], results[name], words, expected, 34350 + group)
    for result in results.values():
        result['shots'] = 4096
        if any(result[k] for k in ('value_mismatches', 'phase_mismatches', 'ancilla_mismatches')):
            raise AssertionError(result)
    return results


def scenarios(tables):
    """Force low weight, high weight and all admissible anchor overlaps."""
    rng = np.random.default_rng(3435)
    available = np.setdiff1d(np.arange(4095), ANCHORS)
    rows = np.arange(1, 71)[:, None]
    for trial in range(4):
        for weight in range(36):
            for included in ((), ANCHORS[:1], ANCHORS[1:], ANCHORS):
                if len(included) > weight:
                    continue
                pos = np.r_[np.array(included, dtype=np.int64), rng.choice(available, weight-len(included), replace=False)]
                val = rng.integers(1, 4096, size=weight)
                mask = rng.integers(0, 4096, 4095, dtype=np.uint16)
                if trial == 0:
                    mask[:] = 0
                elif trial == 1:
                    mask[:] = 4095
                syn = np.bitwise_xor.reduce(tables.antilog[(tables.log[val] + rows * pos) % 4095], axis=1)
                phase = sum(int(x).bit_count() for x in val & mask[pos]) & 1
                yield syn, mask, phase


def write_records(path, shards):
    with path.open('wb') as records:
        for syndrome, mask, phase in shards:
            records.write(np.asarray(syndrome, dtype='<u2').tobytes())
            records.write(np.asarray(mask, dtype='<u2').tobytes())
            records.write(bytes([phase]))


def cpu_command(args, samples, output, with_phase=False):
    command = [str(args.cpu.resolve()), str(samples), str(output), *map(str, ANCHORS)]
    if with_phase:
        command.append('--with-phase')
    return command


def run_cpu(args, samples, output, with_phase=False):
    command = cpu_command(args, samples, output, with_phase)
    completed = subprocess.run(command, check=True, capture_output=True, text=True)
    return json.loads(completed.stdout)


def evaluate_salt(args, official, spec, tables, weights, salt, tag, circuits):
    folder = args.scratch / tag
    folder.mkdir(exist_ok=True)
    every_seed = seeds(spec, official, salt, args.seed_hash)
    reference_inputs = folder / 'raw.bin'
    phase_boundaries = folder / 'phase-boundary.bin'
    output = folder / 'boundary.bin'
    input_digest = hashlib.sha256()
    phase_command = cpu_command(args, '-', phase_boundaries, True)
    phase_runner = subprocess.Popen(phase_command, stdin=subprocess.PIPE, stdout=subprocess.PIPE) if args.phase_batches else None
    try:
        with reference_inputs.open('wb') as raw:
            phase_records = np.empty(LANES, dtype=[('syndrome', '<u2', 70), ('mask', '<u2', 4095), ('phase', 'u1')])
            for i, (sample, _) in enumerate(every_seed):
                rng = np.random.default_rng(int.from_bytes(sample, 'little'))
                sy, masks, signs = official.sample_shots(spec, tables, rng, LANES, weights)
                sy = sy.astype('<u2')
                raw.write(sy.tobytes())
                if i < args.native_batches:
                    for values in (sy, masks.astype('<u2'), signs):
                        input_digest.update(values.tobytes())
                if phase_runner and i < args.phase_batches:
                    phase_records['syndrome'] = sy
                    phase_records['mask'] = masks
                    phase_records['phase'] = signs
                    phase_runner.stdin.write(phase_records.tobytes())
                    if i + 1 == args.phase_batches:
                        phase_runner.stdin.close()
        phase_report = None
        if phase_runner:
            phase_report = json.loads(phase_runner.stdout.read())
            if phase_runner.wait():
                raise subprocess.CalledProcessError(phase_runner.returncode, phase_command)
    finally:
        if phase_runner:
            if phase_runner.poll() is None:
                phase_runner.kill()
            phase_runner.wait()
            phase_runner.stdin.close()
            phase_runner.stdout.close()

    cpu = run_cpu(args, reference_inputs, output)
    if phase_report:
        cpu['phase_independent_root_scan'] = phase_report
    raw_words = np.memmap(reference_inputs, mode='r', dtype='<u2', shape=(spec.num_shots, 70))
    boundaries = np.memmap(output, mode='r', dtype='<u2', shape=(spec.num_shots, 9))
    tally = {name: fields | {'value_mismatches': 0, 'phase_mismatches': 0, 'ancilla_mismatches': 0}
             for name, (_, fields) in circuits.items()}
    a0, b0 = tables.antilog[list(ANCHORS)]
    for i, (_, measurement) in enumerate(every_seed[:args.native_batches]):
        sim_seed = int.from_bytes(measurement, 'little')
        sl = slice(i * LANES, (i+1) * LANES)
        raw = raw_words[sl]
        projected = raw.copy()
        projected[:, 2:] ^= field_product(tables, a0 ^ b0, raw[:, 1:-1]).astype('<u2')
        projected[:, 2:] ^= field_product(tables, field_product(tables, a0, b0), raw[:, :-2]).astype('<u2')
        words = boundaries[sl]
        a, b, c, d, r, s = words[:, :6].T
        projective = words.copy()
        projective[:, 7] = field_product(tables, d, r) ^ field_product(tables, b, s)
        projective[:, 8] = field_product(tables, c, r) ^ field_product(tables, a, s)
        for name, inputs, expected in (('projection', raw, projected), ('roundtrip', raw, raw),
                                       ('projective', words[:, :6], projective),
                                       ('normalised', words[:, :6], words)):
            verify_replay(official, circuits[name][0], tally[name], inputs, expected, sim_seed)

    for result in tally.values():
        result['shots'] = args.native_batches * LANES
        result['mean_paid'] = result['executed_paid'] / result['shots']
        if any(result[key] for key in ('value_mismatches', 'phase_mismatches', 'ancilla_mismatches')):
            raise AssertionError(result)
    return {'salt': salt, 'sampler_shots': spec.num_shots, 'cpu': cpu, 'native': tally,
            'native_prefix_sample_and_measurement_seeds_sha256': hashlib.sha256(every_seed[:args.native_batches].tobytes()).hexdigest(),
            'native_prefix_sample_bytes_sha256': input_digest.hexdigest(), 'raw_words_sha256': sha(reference_inputs),
            'cpu_boundary_sha256': sha(output)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verifier', type=Path, required=True)
    parser.add_argument('--cpu', type=Path, required=True)
    parser.add_argument('--kmb-dir', type=Path, required=True)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    parser.add_argument('--seed-hash', default=REFERENCE)
    parser.add_argument('--batches', type=int, default=400)
    parser.add_argument('--native-batches', type=int, default=100)
    parser.add_argument('--phase-batches', type=int, default=8)
    parser.add_argument('--workers', type=int, choices=(1, 2), default=2)
    args = parser.parse_args()
    if not (1 <= args.native_batches <= args.batches <= 400 and 0 <= args.phase_batches <= args.batches):
        raise ValueError('Invalid batch counts')
    if importlib.metadata.version('kickmix') != '1.0.0':
        raise ValueError('This replay is pinned to KickMix 1.0.0')
    args.scratch.mkdir(exist_ok=True, parents=True)
    official = load_verifier(args.verifier)
    spec = official.ProblemSpecDQI.benchmark_instance(num_shots=args.batches * LANES)
    tables = official.FieldTables(km.GF2Field(12))
    if tables.antilog[1] != 2 or tables.antilog[12] != 0x53:
        raise ValueError('Field basis or primitive element differs from the generator')
    weights = official.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r)**2
    circuits = {name: read_circuit(args.kmb_dir, name, width) for name, width in
                [('projection', 840), ('roundtrip', 840), ('projective', 108), ('normalised', 141)]}
    forced = args.scratch / 'forced.bin'
    write_records(forced, scenarios(tables))
    forced_report = run_cpu(args, forced, args.scratch / 'forced-boundary.bin', True)
    print('forced', forced_report, flush=True)
    determinant_report = check_determinants(official, tables, circuits)

    def evaluate(pair):
        salt, tag = pair
        result = evaluate_salt(args, official, spec, tables, weights, salt, tag, circuits)
        print(tag, result['cpu'], flush=True)
        return result

    with ThreadPoolExecutor(max_workers=args.workers) as workers:
        panels = list(workers.map(evaluate, zip(SALTS, ('default', 'notebook'), strict=True)))
    report = {'seed_reference_kmb_sha256': args.seed_hash, 'official_verifier_sha256': VERIFIER,
              'evaluation': 'official sampler inputs only; no official score for fragments',
              'anchor_positions': ANCHORS, 'kickmix': '1.0.0', 'numpy': np.__version__,
              'forced_cpu': forced_report, 'determinant_sweep_native': determinant_report, 'panels': panels}
    args.report.write_text(json.dumps(report, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
