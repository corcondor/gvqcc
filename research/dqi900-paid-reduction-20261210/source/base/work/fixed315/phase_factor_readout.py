"""Test one exact packed-pair convention against the live 900Q boundary."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from compact_charts import FoldedRuntime, ROOT, measure
from phase_connector_audit import ENGINE, LocatorView, POSITIONS, SHA, build, paid_only, root_table


def field_multiply(a, b):
    if not a or not b:
        return 0
    table = measure.TABLES
    return int(table.antilog[(int(table.log[a]) + int(table.log[b])) % 4095])


def pack_pair_inputs(roots):
    # Choose one reproducible exact packing. Padding roots would carry zero
    # amplitude in the donor. This test only reads its necessary b,z inputs.
    support = sorted(int(x) for x in roots)
    used = set(support)
    padding = [v for v in range(1, 4096) if v not in used][:35-len(support)]
    points = sorted(support + padding)
    if len(points) != 35 or len(set(points)) != 35:
        raise ValueError('The live support does not fit seventeen pairs and a singleton')
    inputs = []
    for left, right in zip(points[:34:2], points[1:34:2], strict=True):
        b = left ^ right
        z = field_multiply(left, LocatorView.field_power(b, -1))
        z ^= z & 1
        if {field_multiply(b, z), field_multiply(b, z ^ 1)} != {left, right}:
            raise ValueError('The packed pair does not reconstruct both roots')
        inputs.extend((b, z))
    inputs.append(points[-1])
    return sum(value << (12*i) for i, value in enumerate(inputs))


def affine_test(frames):
    basis = {}
    contradictions = 0
    first = None
    seen = 0
    for label, quantum, roots in frames:
        for lane, (packed, points) in enumerate(zip(quantum, roots, strict=True)):
            q = int.from_bytes(packed.tobytes(), 'little') | (1 << 900)
            y = pack_pair_inputs(points)
            witness = 1 << seen
            seen += 1
            while q:
                pivot = q.bit_length() - 1
                if pivot not in basis:
                    basis[pivot] = (q, y, witness)
                    break
                prior, value, combination = basis[pivot]
                q ^= prior
                y ^= value
                witness ^= combination
            if q == 0 and y:
                contradictions += 1
                if first is None:
                    first = dict(frame=label, lane=lane, participating_rows=witness.bit_count(), nonzero_output_bits=y.bit_count())
    return dict(shots=seen, input_affine_rank=len(basis),
                independent_constant_wire_upper_bound=901-len(basis), dependent_rows=seen-len(basis),
                dependent_rows_violating_affine_map=contradictions, first_contradiction=first)


def run(args):
    _, circuits, positions, _ = build({'normalizer_end': POSITIONS['normalizer_end']})
    circuit = circuits['normalizer_end']
    engine = FoldedRuntime(ENGINE, circuit, scored_only=True, fuse_gray=True, extra_seams=True)
    s, m, a = measure.official.validate_registers(circuit, measure.SPEC)
    interface = measure.km.array(s), measure.km.array(m), a
    view = LocatorView()
    fixed = None
    if args.fixed_public_mask:
        _, sample, _ = measure.seed_pairs(SHA, '')[0]
        fixed = measure.ordinary(sample)[1][0]

    def capture(task):
        salt, start, sample, seed = task
        data = measure.ordinary(sample)
        if fixed is not None:
            syndromes, masks, expected = data
            data = syndromes, np.broadcast_to(fixed, masks.shape).copy(), expected
        q, _, _ = paid_only(engine, circuit, interface, data, seed)
        table = view.decode(q)
        if np.count_nonzero(table[:, 35] != 1):
            raise ValueError('The physical locator is not monic')
        roots = [measure.TABLES.antilog[:4095][line] for line in root_table(table)]
        quantum = np.packbits(np.unpackbits(q, axis=1, bitorder='little').T, axis=1, bitorder='little')
        label = {'salt': salt, 'start': start}
        print(label, 'nonzero roots', min(map(len, roots)), max(map(len, roots)), flush=True)
        return label, quantum, roots

    jobs = [(salt, *r) for salt in measure.SALTS for r in measure.seed_pairs(SHA, salt)[:args.batches]]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        frames = list(pool.map(capture, jobs))
    result = affine_test(frames)
    split = sum(len(roots) == 35 for _, _, batch in frames for roots in batch)
    measure.json_write(args.out, dict(sha256=SHA, cut=positions['normalizer_end'], fully_split_35=split,
                                    fixed_public_mask=args.fixed_public_mask,
                                    pairing='Numeric field order, padding with least unused nonzero values', **result))
    print(result, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--batches', type=int, default=2)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--fixed-public-mask', action='store_true')
    parser.add_argument('--out', type=Path, default=ROOT/'outputs/GVQCC_900Q_56db8889_phase_factor_readout.json')
    run(parser.parse_args())
