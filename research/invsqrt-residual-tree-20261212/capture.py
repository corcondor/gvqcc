"""Recover the pinned phase predicates with a Native KickMix binary-marker replay."""

import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys

import kickmix as km
import numpy as np

from phase_fit import INPUTS, PARENT, REMOVED
from residual_tree import as_kmx


VERIFIER = "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a"
FIELDS = np.dtype([("error0", "<i8"), ("error1", "<i8"), ("tolerance", "<i8"),
                   ("activated", "u1"), ("parent_error", "<i8")])


def load_judge(path):
    if sha256(path.read_bytes()).hexdigest() != VERIFIER:
        raise ValueError("The verifier bytes differ from the recorded version")
    module = importlib.util.spec_from_file_location("verify_submission_invsqrt", path)
    judge = importlib.util.module_from_spec(module)
    sys.modules[module.name] = judge
    module.loader.exec_module(judge)
    return judge


def mark(circuit, judge):
    header = []
    body = []
    rotations = []
    angles = {}
    for op in str(circuit).splitlines():
        if not op.strip():
            continue
        if op.startswith(("REGISTER ", "APPEND_TO_REGISTER ")):
            header.append(op)
        elif not op.startswith("Z_POW "):
            body.append(op)
        else:
            opcode, wire, angle, *guard = op.split()
            value = Fraction(angle)
            replacement = "0.0"
            if judge.z_pow_class(value) == "rotation":
                assert not guard
                rotations.append(len(body))
                angles[len(body)] = (value + 1) % 2 - 1
                replacement = as_kmx(Fraction(1, 1 << (64 - len(rotations))))
            body.append(" ".join((opcode, wire, replacement, *guard)))
    assert len(body) == len(circuit) and len(rotations) == 33
    assert tuple(sorted(rotations, key=lambda pc: abs(angles[pc]))[:2]) == REMOVED
    return km.Circuit("\n".join(header + body) + "\n"), rotations, tuple(angles[pc] for pc in REMOVED)


def run(judge, spec, circuit, xs):
    x, work = judge.validate_registers(circuit, spec)
    sim = km.Simulator(batch_size=len(xs), debug_print=False, counting_operations=False, seed=3710287)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(x, judge.to_bits(xs, spec.width))
    sim.do(circuit)
    if not np.array_equal(judge.from_bits(sim.read_across_shots(x)), xs) or sim.read_across_shots(work).any():
        raise ValueError(f"Input or scratch restoration failed at x={xs[0]}")
    return sim


def capture(judge, circuit, out, limit, batch):
    spec = judge.ProblemSpecInvSqrt.for_n_p(10)
    assert spec.max_x == INPUTS and 1 <= limit <= INPUTS
    marker, pcs, (a, b) = mark(circuit, judge)
    ia, ib = (pcs.index(pc) for pc in REMOVED)
    table = (Fraction(0), a, b, a+b)
    out.mkdir(parents=True, exist_ok=True)
    trace = np.lib.format.open_memmap(out / "selector-domain.npy", mode="w+", dtype=FIELDS, shape=(limit,))
    bits = np.memmap(out / "selector-rotation-bits.bin", mode="w+", dtype="<u8", shape=(limit,))
    for begin in range(0, limit, batch):
        end = min(begin + batch, limit)
        xs = np.arange(begin + 1, end + 1, dtype=np.uint64)
        sim = run(judge, spec, marker, xs)
        code = np.fromiter((judge.half_turns_to_units(sim.read_shot_phase(i)) & ((1 << len(pcs)) - 1)
                            for i in range(len(xs))), dtype=np.uint64, count=len(xs))
        del sim
        bits[begin:end] = code
        selected = (((code >> ia) & 1) | (((code >> ib) & 1) << 1)).astype(np.uint8)
        target, tolerance = judge.reference_values(spec, xs)
        parent = run(judge, spec, circuit, xs)
        packed = np.empty((3, len(xs)), dtype=np.uint64)
        for i, pair in enumerate(selected):
            phase = parent.read_shot_phase(i)
            raw = phase - table[pair]
            packed[:, i] = tuple(judge.half_turns_to_units(v) for v in (raw, raw + a + b, phase))
        e0, e1, ep = (packed - target).view(np.int64)
        trace[begin:end] = np.rec.fromarrays((e0, e1, tolerance, selected, ep), dtype=FIELDS)
        if end == limit or begin % (16 * batch) == 0:
            print(f"{end}/{limit}", flush=True)
    trace.flush()
    bits.flush()
    (out / "selector-domain.json").write_text(json.dumps(dict(parent_sha256=PARENT, inputs=limit,
        rotation_pcs=list(REMOVED), half_turn_angles=[str(a), str(b)]), indent=2) + "\n", encoding="utf-8")
    (out / "selector-rotation-bits.json").write_text(json.dumps(pcs) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("verifier", type=Path)
    parser.add_argument("trace", type=Path)
    parser.add_argument("--limit", type=int, default=INPUTS)
    parser.add_argument("--batch", type=int, default=14308)
    args = parser.parse_args()
    if sha256(args.parent.read_bytes()).hexdigest() != PARENT:
        raise ValueError("The parent bytes differ from the recorded KMB")
    capture(load_judge(args.verifier), km.Circuit.from_file(str(args.parent), format="kmb"),
            args.trace, args.limit, args.batch)


if __name__ == "__main__":
    main()
