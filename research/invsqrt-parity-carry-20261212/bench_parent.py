"""Replay the separately obtained v2 InvSqrt parent on the same chart ranges."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import kickmix as km
import numpy as np


V2_SHA = "b0be5e29e509ef3fdca1c406c3a96380d100991e428f612f15c35718abb9f6d1"
CHART_SIZE = 65536
BATCH = 1024


def replay(circuit, chart, seed):
    start = (1 << 21) + chart * CHART_SIZE
    ref = 1 / np.sqrt(np.arange(start, start + CHART_SIZE))
    tolerance = ref * 2.**-24
    wires = [km.q(i) for i in range(circuit.num_qubits)]
    paid = t_count = 0
    rotations = set()
    max_ratio, margin = 0., 1.
    for lo in range(0, CHART_SIZE, BATCH):
        sample = range(start + lo, start + lo + BATCH)
        words = [sum(((x >> bit) & 1) << i for i, x in enumerate(sample)) for bit in range(len(wires))]
        sim = km.Simulator(batch_size=BATCH, counting_operations=True, seed=seed + lo)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(wires, words)
        sim.do(circuit)
        assert list(sim.read_across_shots(wires, out=int)) == words
        stats = sim.operation_statistics()
        paid += stats.num_toffoli_like
        t_count += stats.num_t_like
        rotations.add(stats.num_z_pow(min_clifford_hierarchy_level=4) / BATCH)
        for i in range(BATCH):
            error = abs(float((sim.read_shot_phase(i) / 2) % 1) - ref[lo + i])
            assert error <= tolerance[lo + i], (start + lo + i, error, tolerance[lo + i])
            max_ratio = max(max_ratio, error / tolerance[lo + i])
            margin = min(margin, tolerance[lo + i] - error)
    assert len(rotations) == 1
    return dict(chart=chart, seed=seed, x_start=start, shots=CHART_SIZE, phase_errors=0,
                restore_errors=0, paid=paid, t_count=t_count, rotations_per_shot=rotations.pop(),
                max_error_over_tolerance=max_ratio, margin_turns=margin)


def aggregate(rows, width):
    shots = sum(row["shots"] for row in rows)
    paid = sum(row["paid"] for row in rows) / shots
    t_count = sum(row["t_count"] for row in rows) / shots
    rotations, = {row["rotations_per_shot"] for row in rows}
    margin = min(row["margin_turns"] for row in rows)
    epsilon = math.pi * margin / rotations
    cost = width * (paid + (t_count + rotations * (.56 * math.log2(1 / epsilon) + 5.3)) / 4)
    return dict(shots=shots, mean_paid=paid, mean_t_count=t_count,
                fine_rotations_per_shot=rotations, cost_in_scope=cost,
                margin_turns=margin, synthesis_epsilon=epsilon)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    assert hashlib.sha256(args.parent.read_bytes()).hexdigest() == V2_SHA
    circuit = km.Circuit.from_file(str(args.parent))
    assert circuit.num_qubits == 36
    checks = []
    for chart in range(3):
        for seed in (37, 217):
            check = replay(circuit, chart, seed)
            checks.append(check)
            print(json.dumps(check), flush=True)
    costs = {str(chart): aggregate([r for r in checks if r["chart"] == chart], 36) for chart in range(3)}
    costs["1+2"] = aggregate([r for r in checks if r["chart"] in (1, 2)], 36)
    args.out.write_text(json.dumps(dict(q=36, parent_sha256=V2_SHA, checks=checks, costs=costs), indent=2) + "\n")
