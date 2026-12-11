"""Verify the original decoder's live amplitude at physical root-test boundaries."""

import argparse
from pathlib import Path
import sys

import numpy as np

from full_residue_phase import HERE, ROOT, find_cells, measure_module, read_shared_parent
from residues import gf


def support(measure, seed):
    spec = measure.SPEC
    rng = np.random.default_rng(seed)
    weights = rng.choice(len(measure.WEIGHTS), size=256, p=measure.WEIGHTS)
    masks = rng.integers(0, (1 << spec.degree)-1, size=(256, spec.m), endpoint=True, dtype=np.int64)
    result = []
    for weight in weights:
        if not weight:
            result.append({})
            continue
        positions = rng.choice(spec.m, size=weight, replace=False)
        values = rng.integers(1, (1 << spec.degree)-1, size=weight, endpoint=True, dtype=np.int64)
        result.append(dict(zip(map(int, positions), map(int, values), strict=True)))
    sy, observed_masks, _ = measure.ordinary(seed)
    if not np.array_equal(masks, observed_masks):
        raise ValueError("The independent oracle did not reproduce the public masks")
    for row, errors in zip(sy, result, strict=True):
        positions, am = np.array(list(errors), dtype=int), np.array(list(errors.values()), dtype=int)
        exponents = (measure.TABLES.log[am][None, :] + np.arange(1, 71)[:, None]*positions[None, :]) % 4095
        if not np.array_equal(row, np.bitwise_xor.reduce(measure.TABLES.antilog[exponents], axis=1)):
            raise ValueError("The independent oracle did not reproduce the raw syndromes")
    return sy, masks, result


def snapshot(circuit, runtime, measure, data, seed, flags, word, locator):
    import kickmix as km

    sy, masks, errors = data
    sw, mw, _ = measure.official.validate_registers(circuit, measure.SPEC)
    sim = runtime.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=seed)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(km.array(sw), measure.bits_low_memory(sy, 12))
    bits = np.vstack((measure.bits_low_memory(masks, 12), np.zeros((2, 256), dtype=bool)))
    sim.write_across_shots(km.array([*mw, *(km.b(i) for i in flags)]), bits)
    sim.do(circuit)
    signaled = np.unpackbits(sim.b[-2:], axis=1, bitorder="little")
    if not np.all(signaled.sum(axis=0) == 1):
        raise ValueError("The two coordinate flags are not exclusive and exhaustive")
    roots = np.flatnonzero(~np.any(np.unpackbits(sim.q[list(locator)], axis=1, bitorder="little"), axis=0))
    values = np.unpackbits(sim.q[list(word)], axis=1, bitorder="little")
    amplitudes = (1 << np.arange(12)) @ values
    observations = []
    for lane in roots:
        chart = errors[lane]
        if signaled[1, lane]:
            chart = {(-j) % 4095: gf.m(value, gf.pw(gf.E[j], 71)) for j, value in chart.items()}
        observations.append((int(lane), int(amplitudes[lane]), chart))
    return observations


def run(project, parent, cell_file, output):
    measure = measure_module(project)
    from replay659 import Circuit, FoldedRuntime, Ops, Piece, small

    tape, alias, original = read_shared_parent(parent, HERE / "compact659-selected/two.log")
    seeds = ((202612070832, 1230401), (202612070933, 1230401), (202612101231, 5468002), (202612111024, 81278))
    data = [(support(measure, sample), seed) for sample, seed in seeds]
    body = np.loadtxt(cell_file, dtype=int)
    selected = (1, 42, 249, 1222)
    records = []
    for index, (cut, _, rows, cell) in enumerate(find_cells(tape, cell_file)):
        if index not in selected:
            continue
        opens = np.count_nonzero(tape.ops[:cut] == 129) - np.count_nonzero(tape.ops[:cut] == 1)
        assert opens >= 0
        g = tape.geometry([cut])[cut]
        prefix = Piece("live residue probe", tuple(col[:g[j-1]] for j, col in sorted(tape.planes.items())), False)
        finish = Ops()
        for _ in range(opens):
            finish.pop()
        probe = Circuit(alias, [*original.pieces[:-1], prefix, small("close probe scopes", finish, False)],
                        {}, original.num_bits)
        runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", probe, scored_only=True,
                                fuse_gray=True, extra_seams=True)
        a, b = map(int, body[index, :2])
        offset = cut - cell.swaps_in[0] - 410342
        segment = rows[a-offset:b-offset+1]
        end = next(i for i, row in enumerate(segment) if row[0] == 48)
        root_word = tuple(dict.fromkeys(row[1] for row in segment[:end] if row[0] == 17))
        if len(root_word) != 12:
            raise ValueError("The root test does not read exactly twelve locator bits")
        seen = [x for batch, seed in data for x in snapshot(probe, runtime, measure, batch, seed,
                                                          (original.num_bits-5, original.num_bits-4),
                                                          cell.amplitude, root_word)]
        # The point is the single locator root common to every shot activating this cell.
        positions = set.intersection(*(set(chart) for _, value, chart in seen if value))
        tests = []
        for position in sorted(positions):
            pairs = [(chart[position], value) for _, value, chart in seen if value]
            matches = []
            for reversed_bits in (False, True):
                for power in (1 << j for j in range(12)):
                    for rotation in range(12):
                        coefficients = set()
                        for expected, observed in pairs:
                            if reversed_bits:
                                observed = int(f"{observed:012b}"[::-1], 2)
                            bits = ((observed << rotation) | (observed >> (12-rotation))) & 4095
                            coefficients.add(gf.m(bits, gf.pw(expected, -power)))
                        if len(coefficients) == 1:
                            matches.append(dict(reversed_bits=reversed_bits, power=power,
                                                rotation=rotation, multiplier=coefficients.pop()))
            tests.append(dict(position=position, physical_and_raw_pairs=pairs, matches=matches))
        item = dict(cell=index, ordinary_root_events=len(seen), nonzero=sum(bool(x[1]) for x in seen),
                    candidates=tests, physical_amplitude_wires=cell.amplitude, root_test_wires=root_word)
        print(item, flush=True)
        records.append(item)
        if index == selected[-1]:
            break
    measure.json_write(output, dict(sample_seeds=[x[0] for x in seeds], checked=records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--parent", type=Path, default=ROOT / "outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--cell-file", type=Path, default=ROOT / "work/norm900/baseline-phase-cells.tsv")
    run(**vars(parser.parse_args()))
