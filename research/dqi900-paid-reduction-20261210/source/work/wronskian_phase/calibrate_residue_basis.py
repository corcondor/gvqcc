"""Measure all 4,026 live residue encodings on ordinary, independent input."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from check_live_residue import support
from full_residue_phase import HERE, ROOT, find_cells, linear, measure_module, read_shared_parent
from residues import gf


def probe_circuit(tape, alias, original, cells):
    from replay659 import Circuit, Ops, Piece, small

    table = np.loadtxt(cells, dtype=int)
    probes = []
    interior = []
    for index, (cut, last, rows, cell) in enumerate(find_cells(tape, cells)):
        lo = cut - cell.swaps_in[0] - 410342
        a, b = map(int, table[index, :2])
        segment = rows[a-lo:b-lo+1]
        phase = next(i for i, row in enumerate(segment) if row[0] == 48)
        locator = tuple(dict.fromkeys(row[1] for row in segment[:phase] if row[0] == 17))
        if len(locator) != 12:
            raise ValueError("Expected a twelve-bit locator evaluation")
        probes.append((cut, (*cell.amplitude, *locator)))
        interior.append(last)
    geometry = tape.geometry([0, interior[-1], *(cut for cut, _ in probes)])
    prefix = list(original.pieces[:-1])
    cursor, next_bit = 0, 900
    for cut, wires in probes:
        prefix.append(Piece("decoder before probe", tuple(tape.planes[j+1][geometry[cursor][j]:geometry[cut][j]]
                                                          for j in range(9)), False))
        ops = Ops()
        for q in wires:
            ops.op(33, q, next_bit)
            next_bit += 1
        prefix.append(small("copy probe bits", ops, False))
        cursor = cut
    end = interior[-1]
    prefix.append(Piece("probe tail", tuple(tape.planes[j+1][geometry[cursor][j]:geometry[end][j]]
                                            for j in range(9)), False))
    finish = Ops()
    opens = np.count_nonzero(tape.ops[:end] == 129) - np.count_nonzero(tape.ops[:end] == 1)
    for _ in range(opens):
        finish.pop()
    prefix.append(small("close probe scopes", finish, False))
    diagnostic = SimpleNamespace(**vars(alias))
    diagnostic.h = (alias.h[0], next_bit, *alias.h[2:])
    return Circuit(diagnostic, prefix, {}, original.num_bits), len(probes)


def sample(measure, original, probe, runtime, num, seed):
    import kickmix as km

    sy, masks, inputs = support(measure, seed)
    s, m, _ = measure.official.validate_registers(original, measure.SPEC)
    flags = [km.b(original.num_bits-5), km.b(original.num_bits-4)]
    sim = runtime.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=seed ^ 0x74c60)
    sim.use_same_registers_as(probe)
    sim.write_across_shots(km.array(s), measure.bits_low_memory(sy, 12))
    sim.write_across_shots(km.array([*m, *flags]), np.vstack((measure.bits_low_memory(masks, 12),
                                                           np.zeros((2, 256), dtype=bool))))
    sim.do(probe)
    choice = np.unpackbits(sim.b[-2:], axis=1, bitorder="little")
    if not np.all(choice.sum(axis=0) == 1):
        raise ValueError("Unexpected coordinate selection at the residue walk")
    chart = [{(-j) % 4095: gf.m(v, gf.pw(gf.E[j], 71)) for j, v in e.items()} if change else e
             for e, change in zip(inputs, choice[1], strict=True)]
    captured = np.unpackbits(sim.q[900:].reshape(num, 24, 32), axis=2, bitorder="little")
    support_hits = ~np.any(captured[:, 12:], axis=1)
    amp = np.einsum('ijk,j->ik', captured[:, :12], 1 << np.arange(12), dtype=np.uint16, casting='unsafe')
    hit, lanes = np.nonzero(support_hits & (amp != 0))
    return hit, lanes, amp[hit, lanes], chart


class Encoding:
    def __init__(self):
        self.positions = None
        self.observations = []

    def record(self, observed, errors):
        if self.positions is None:
            self.positions = set(errors)
        else:
            self.positions.intersection_update(errors)
        self.observations.append((observed, errors))

    def solve(self):
        if not self.positions or len(self.positions) != 1:
            return dict(events=len(self.observations), candidates=sorted(self.positions or ()))
        position, = self.positions
        basis = [None] * 12
        inconsistent = 0
        coefficients = set()
        for observed, amplitudes in self.observations:
            expected = amplitudes[position]
            coefficients.add(gf.m(observed, gf.pw(expected, -1)))
            while expected:
                b = expected.bit_length()-1
                if basis[b] is None:
                    basis[b] = expected, observed
                    break
                u, v = basis[b]
                expected, observed = expected ^ u, observed ^ v
            if not expected and observed:
                inconsistent += 1
        columns = []
        if all(basis) and not inconsistent:
            for _, (value, result) in enumerate(basis):
                for j, column in enumerate(columns):
                    if value >> j & 1:
                        result ^= column
                columns.append(result)
        return dict(position=position, events=len(self.observations), rank=sum(x is not None for x in basis),
                    inconsistencies=inconsistent, scalars=len(coefficients), basis_columns=columns)


def run(args):
    measure = measure_module(args.project)
    from replay659 import FoldedRuntime

    tape, alias, original = read_shared_parent(args.parent, HERE / "compact659-selected/two.log")
    probe, points = probe_circuit(tape, alias, original, args.cells)
    runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", probe, scored_only=True,
                            fuse_gray=True, extra_seams=True)
    encoding = [Encoding() for _ in range(points)]
    observed = np.zeros(points, dtype=int)
    errors_per_site = np.zeros(points, dtype=int)
    if args.verify:
        known = json.loads(args.verify.read_text(encoding="utf-8"))
        cells = known["cells"]
        if len(cells) != points or any(len(row.get("basis_columns", ())) != 12 for row in cells):
            raise ValueError("The calibration does not cover the diagnostic circuit")
        seeds = list(range(202612112400, 202612112400 + args.batches))
        if set(seeds) & set(known["sample_seeds"]):
            raise ValueError("The holdout shares calibration inputs")
    else:
        seeds = list(range(202612110024, 202612110024 + args.batches))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        evaluate = lambda value: sample(measure, original, probe, runtime, points, value)
        for i, (sites, lanes, words, errors) in enumerate(pool.map(evaluate, seeds), 1):
            for site, lane, word in zip(sites, lanes, words, strict=True):
                if args.verify:
                    reference = cells[site]
                    source = errors[lane].get(reference["position"], 0)
                    observed[site] += 1
                    errors_per_site[site] += linear(reference["basis_columns"], source) != word
                else:
                    encoding[site].record(int(word), errors[lane])
            if i % 4 == 0 or i == len(seeds):
                print("Live encoding batches", i, "of", len(seeds), flush=True)
    if args.verify:
        record = dict(sample_seeds=seeds, shots=256 * len(seeds), sites=points,
                      covered_sites=int((observed != 0).sum()), examined_roots=int(observed.sum()),
                      min_roots_in_site=int(observed.min()), mismatches=int(errors_per_site.sum()))
        measure.json_write(args.out, record)
        print(json.dumps(record), flush=True)
        if record["mismatches"] or record["covered_sites"] != points:
            raise ValueError("Independent data disagree with the physical basis mapping")
        return
    result = [point.solve() for point in encoding]
    measure.json_write(args.out, dict(sample_seeds=seeds, cells=result))
    from collections import Counter
    print(Counter((r.get('rank'), bool(r.get('inconsistencies')), bool(r.get('basis_columns'))) for r in result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--parent", type=Path, default=ROOT / "outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--cells", type=Path, default=ROOT / "work/norm900/baseline-phase-cells.tsv")
    parser.add_argument("--batches", type=int, default=32)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--verify", type=Path, help="Check a calibration from disjoint ordinary samples")
    run(parser.parse_args())
