"""Emit #682 transforms with reversible, phase-correct zero-pivot scaling.

Set PYTHONPATH to the pinned sources produced by stage_reference.py.
"""

import argparse
from itertools import groupby
import json
from pathlib import Path

import deferred
import forney as field
import packed_return
import solve


def conjunction(circuit, controls, scratch):
    """Keep the AND chain live until the caller has consumed its last bit."""
    assert len(controls) == len(scratch) + 1
    assert len(set(controls + scratch)) == len(controls + scratch)
    chain = list(zip(controls[1:], controls[:1] + scratch[:-1], scratch))
    for right, left, target in chain:
        circuit.ccx(left, right, target)
    return chain


def erase_conjunction(circuit, chain):
    for right, left, target in reversed(chain):
        circuit.cz(left, right, circuit.hmr(target))


def append(circuit, block):
    offset = circuit.c
    for gate in block.g:
        opcode, a, b, target, measure, condition = gate
        if opcode & 192:
            if opcode & 64:
                measure += offset
            if opcode & 128:
                condition += offset
            gate = opcode, a, b, target, measure, condition
        circuit.g.append(gate)
    circuit.c += block.c


def scaler_pair(gate):
    return (gate[2], gate[3]) if gate[0] == "S" else None


def emit(ops, work):
    circuit = field.Circuit()
    circuit.q, circuit.c = 888, 0
    # q852..863 is the multiplication temp. q864..874 is idle in S runs and
    # may overlap the reciprocal scratch used by I outside these runs.
    scratch = work[2][:11]
    scales = runs = 0
    for pair, stream in groupby(ops, key=scaler_pair):
        block = list(stream)
        if pair is None:
            append(circuit, solve.emit(block, work))
            continue
        d, di = pair
        assert len(set(d + di + scratch)) == 35
        assert all(set(a).isdisjoint(d + di + scratch) for _, a, _, _ in block)
        for wire in d:
            circuit.x(wire)
        chain = conjunction(circuit, d, scratch)
        for wire in d:
            circuit.x(wire)
        z = scratch[-1]
        # (d, d^-1)=(0,0) becomes (1,1). Both words stay unchanged by S.
        for wire in (d[0], di[0]):
            circuit.cx(z, wire)
        append(circuit, solve.emit(block, work))
        for wire in (di[0], d[0]):
            circuit.cx(z, wire)
        for wire in d:
            circuit.x(wire)
        erase_conjunction(circuit, chain)
        for wire in d:
            circuit.x(wire)
        scales += len(block)
        runs += 1
    return circuit, scales, runs


def build_transform(profile, prefix):
    solve.Fusion = deferred.Deferred
    tape, work = solve.construct(profile)
    packed_return.check_rank42()
    results = []
    for direction, ops in (("forward", iter(tape.ops)), ("reverse", solve.reverse_ops(tape.ops))):
        circuit, scales, runs = emit(ops, work)
        result = solve.serialize(circuit, f"{prefix}_{direction}.kmb")
        assert scales == tape.scales
        result.update(direction=direction, profile=profile, scales=scales,
                      scale_runs=runs, guard_paid=11 * runs, reciprocals=tape.reciprocals)
        print(json.dumps(result), flush=True)
        results.append(result)
        del circuit
    Path(f"{prefix}-totalization.json").write_text(json.dumps(results, indent=2) + "\n")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", default=",".join(map(str, range(16, -1, -1))))
    parser.add_argument("--prefix", default="deferred")
    args = parser.parse_args()
    profile = [int(value) for value in args.profile.split(",")]
    assert profile[-1] == 0 and all(a > b for a, b in zip(profile, profile[1:]))
    build_transform(profile, args.prefix)
