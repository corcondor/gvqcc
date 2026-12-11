"""Measure the phase replacement budget on the SHA-pinned 900Q reference."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from compact_charts import Builder, Circuit, FoldedRuntime, PARENT, PARENT_FILE, Piece, ROOT, Tape, WORK, measure, read_parent, tape_digest
from transfer_command_reduction import read_delta, verified_delta


SHA = '56db88890d55bfd41f303a8e9e6c1911374fa308c4cec6508ee7daa40af2234b'
DELTA_SHA = '09d93a87563501d04d23cc64acd7cd3c856b43ca9d1ce1b972cfd1cc8c94993f'
ENGINE = Path(__file__).with_name('native_gray62.dll')
SOURCE = ROOT / 'outputs/GVQCC_900Q_56db8889_exact_order'
GEOMETRY = WORK / 'wronskian_phase/locator-weight-full'
POSITIONS = {'normalizer_start': 17_090_650, 'normalizer_end': 17_754_780,
             'scan_start': 19_107_008, 'scan_end': 23_906_590}
DONORS = {'448': 32_332, '438': 35_109}
GOAL = 315_000


def locate(pc, splices):
    shift = 0
    for start, end, data in splices:
        if start < pc < end:
            raise ValueError(f'Cut {pc} is inside a changed span')
        if end > pc:
            break
        shift += len(data) - (end - start)
    return pc + shift


def build(cuts=None):
    builder = Builder(read_parent(PARENT_FILE))
    parent = builder.circuit((0, -1), (4096, 4096))
    if tape_digest(parent, builder.tape) != PARENT:
        raise ValueError('The common parent did not reproduce')
    zipped = (SOURCE / 'reconstruction.zip').read_bytes()
    manifest, edits = read_delta(zipped, DELTA_SHA, SHA)
    reference = verified_delta(builder, parent, manifest, edits)
    body_index = next(i for i, piece in enumerate(parent.pieces) if piece is builder.body)
    start = sum(piece.sizes[0] for piece in parent.pieces[:body_index])
    splices = [(left - start, right - start, data) for left, right, data in edits[0]]
    positions = {name: locate(pc, splices) for name, pc in (POSITIONS if cuts is None else cuts).items()}
    body = reference.pieces[body_index]
    raw = Tape.__new__(Tape)
    raw.ops = np.frombuffer(body.planes[0], dtype=np.uint8)
    geometry = raw.geometry(positions.values())
    prefixes = {}
    for name, pc in positions.items():
        part = Piece(name, tuple(plane[:n] for plane, n in zip(body.planes, geometry[pc], strict=True)), False)
        prefixes[name] = Circuit(builder.tape, [*reference.pieces[:body_index], part], {}, reference.num_bits)
    static = {}
    edges = list(positions.items())
    for (left, a), (right, b) in zip(edges, edges[1:]):
        counts = np.bincount(raw.ops[a:b] & 127, minlength=128)
        static[left + '_to_' + right] = {name: int(counts[op]) for name, op in (('CCX', 49), ('CCZ', 48), ('CSWAP', 50), ('HMR', 80))}
    return reference, prefixes, positions, static


def paid_only(runtime, circuit, interface, data, seed):
    s, m, _ = interface
    sy, masks, _ = data
    sim = runtime.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=seed)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(s, measure.bits_low_memory(sy, 12))
    sim.write_across_shots(m, measure.bits_low_memory(masks, 12))
    sim.do(circuit)
    counts = dict(sim.operation_statistics())
    return sim.q, counts, sum(counts.get(name, 0) for name in ('CCX', 'CCZ', 'CSWAP'))


class LocatorView:
    def __init__(self):
        chart = json.loads((GEOMETRY / 'paired-physical-chart.json').read_text(encoding='utf-8'))
        seam = json.loads((GEOMETRY / 'normalization-seam.json').read_text(encoding='utf-8'))
        edge = seam['edges'][str(POSITIONS['normalizer_end'])]['locator']
        if edge['obstructions']:
            raise ValueError('The locator cut has an unsupported nonlinear write')
        self.columns = [int(x, 16) for x in edge['columns']]
        self.inverse_scale = self.field_power(chart['locator']['normalized_fixed_coefficient'], -1)

    @staticmethod
    def field_power(a, n):
        table = measure.TABLES
        return int(table.antilog[(int(table.log[a]) * n) % 4095])

    def decode(self, q):
        bits = np.unpackbits(q, axis=1, bitorder='little')
        packed = [self.columns[900] for _ in range(bits.shape[1])]
        for column, lanes in zip(self.columns[:900], bits, strict=True):
            if column:
                for lane in np.flatnonzero(lanes):
                    packed[lane] ^= column
        coeff = np.array([[(val >> (12*i)) & 4095 for i in range(36)] for val in packed], dtype=np.uint16)
        log, exp = measure.TABLES.log, measure.TABLES.antilog
        return np.where(coeff, exp[(log[coeff].astype(np.int32) + int(log[self.inverse_scale])) % 4095], 0)


def root_table(polynomials):
    table = measure.TABLES
    out = np.zeros((len(polynomials), 4095), dtype=np.uint16)
    x = table.log[table.antilog[:4095]].astype(np.int32)
    for coeff in polynomials.T[::-1]:
        powers = (table.log[out].astype(np.int32) + x) % 4095
        out = np.where(out, table.antilog[powers], 0).astype(np.uint16) ^ coeff[:, None]
    return out == 0


def run(args):
    reference, prefixes, positions, static = build()
    engines = {name: FoldedRuntime(ENGINE, c, scored_only=True, fuse_gray=True, extra_seams=True)
               for name, c in {'full': reference, **prefixes}.items()}
    s, m, a = measure.official.validate_registers(reference, measure.SPEC)
    interface = measure.km.array(s), measure.km.array(m), a
    locator = LocatorView()

    def evaluate(task):
        salt, original = task
        start, seed = original['start'], int(original['measurement_seed'])
        data = measure.ordinary(int(original['sample_seed']))
        observed = measure.raw_batch(engines['full'], reference, interface, *data, seed)
        for field in ('value', 'phase', 'paid'):
            if observed[field] != original[field]:
                raise ValueError(f'The verified original batch changed: {salt} {start} {field}')
        costs, current = {}, None
        for name, c in prefixes.items():
            q, counts, paid = paid_only(engines[name], c, interface, data, seed)
            costs[name] = dict(paid=paid, counts=counts, always_zero=np.flatnonzero(~q.any(axis=1)).tolist())
            if name == 'normalizer_end':
                current = np.count_nonzero(root_table(locator.decode(q)), axis=1)
        windows = {name: costs[right]['paid'] - costs[left]['paid']
                   for name, (left, right) in {'scan': ('scan_start', 'scan_end'),
                                                'normalizer_and_scan': ('normalizer_start', 'scan_end')}.items()}
        print(repr(salt), start, 'full and scan paid per shot', observed['paid']/256, windows['scan']/256,
              'roots', (int(current.min()), int(current.max())), flush=True)
        return dict(salt=salt, start=start, original_paid=observed['paid'], prefix=costs, region_paid=windows,
                    root_counts={int(k): int(v) for k, v in zip(*np.unique(current, return_counts=True))})

    jobs = []
    for salt, filename in zip(measure.SALTS, ('default.jsonl', 'notebook.jsonl'), strict=True):
        originals = measure.read_lines(SOURCE / filename)
        schedule = [(r['start'], int(r['sample_seed']), int(r['measurement_seed'])) for r in originals]
        if schedule != measure.seed_pairs(SHA, salt):
            raise ValueError('The recorded full evaluation uses a different input schedule')
        jobs.extend((salt, original) for original in originals[:args.batches])
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(evaluate, jobs))

    summary = {}
    for salt in measure.SALTS:
        rows = [r for r in results if r['salt'] == salt]
        shots = len(rows)*256
        full = sum(r['original_paid'] for r in rows)/shots
        scan = sum(r['region_paid']['scan'] for r in rows)/shots
        region = sum(r['region_paid']['normalizer_and_scan'] for r in rows)/shots
        summary[salt] = dict(shots=shots, full_mean=full, scan_mean=scan, normalizer_and_scan_mean=region,
                             overhead_if_only_scan_replaced={key: GOAL-full+scan-p for key, p in DONORS.items()},
                             overhead_if_whole_region_replaced={key: GOAL-full+region-p for key, p in DONORS.items()})
    measure.json_write(args.output, dict(sha256=SHA, shots=len(jobs)*256, positions=positions, static=static,
                      scope='Paired phase-stage cost. A connector must also pay for factorization, layout, the scan-exit state and cleanup.', deltas=summary, panels=results))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'outputs/GVQCC_900Q_56db8889_phase_connector.json')
    parser.add_argument('--batches', type=int, default=1)
    parser.add_argument('--workers', type=int, default=2)
    run(parser.parse_args())
