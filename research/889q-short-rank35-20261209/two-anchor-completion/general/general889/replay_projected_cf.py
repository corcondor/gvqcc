"""Replay a native projected continued-fraction transform and its inverse."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import sys

import kickmix as km
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "full889"), str(HERE.parent / "completion")]
from full_tape import BASE_SHA
from measure import TABLES, digest_array, official, ordinary, seed_pairs
from replay import field_product

PARENT = "2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e"
ANCHORS = (127, 3125)


def mul(a, b):
    return field_product(TABLES, a, b).astype("<u2")


def reciprocal(x):
    return TABLES.antilog[(-TABLES.log[np.where(x, x, 1)]) % 4095]


def square_root(x):
    return np.where(x, TABLES.antilog[(2048 * TABLES.log[x]) % 4095], 0).astype("<u2")


def heads(syndrome, pairs):
    out = syndrome.astype("<u2", copy=True)
    a, b = TABLES.antilog[list(ANCHORS)]
    out[:, 2:] ^= mul(a ^ b, syndrome[:, 1:-1]) ^ mul(mul(a, b), syndrome[:, :-2])
    singular = np.zeros(len(out), dtype=bool)
    for first in range(2, 2 + 2 * pairs, 2):
        scale = out[:, first]
        rest = out[:, first + 1 :]
        singular |= (scale == 0) & np.any(rest, axis=1)
        normalised = mul(reciprocal(scale)[:, None], rest)
        inverted = normalised.copy()
        for j in range(1, rest.shape[1]):
            inverted[:, j] ^= np.bitwise_xor.reduce(
                mul(normalised[:, :j], inverted[:, :j][:, ::-1]), axis=1,
            )
        rest[:] = inverted
    return out, singular


def append_continuation(data):
    a, b = TABLES.antilog[list(ANCHORS)]
    n_a = data[:, 1] ^ mul(b, data[:, 0])
    n_b = data[:, 1] ^ mul(a, data[:, 0])
    d_a = d_b = np.ones(len(data), dtype="<u2")
    for gamma, alpha in zip(data[:, 2::2].T, data[:, 3::2].T, strict=True):
        root = square_root(np.where(gamma, gamma, 1))
        gain = reciprocal(root)
        new_d_a, new_d_b = mul(gain, n_a), mul(gain, n_b)
        n_a = mul(root, d_a) ^ mul(alpha ^ a, new_d_a)
        n_b = mul(root, d_b) ^ mul(alpha ^ b, new_d_b)
        d_a, d_b = new_d_a, new_d_b
    root_a = square_root(np.where(n_a, n_a, 1))
    root_b = square_root(np.where(n_b, n_b, 1))
    d_a = mul(mul(root_b, reciprocal(root_a)), d_a)
    d_b = mul(mul(root_a, reciprocal(root_b)), d_b)
    q = d_a ^ d_b
    v = mul(a ^ b, d_a) ^ mul(a, q)
    u = mul(a ^ b, square_root(mul(n_a, n_b)))
    return np.column_stack((n_b, n_a, data[:, 2:], v, q, u))


def reverse_tape(forward, reverse):
    """These X/CX/CCX circuits have no classical scopes or measurements."""
    stride = {tag: (1 if tag == 1 else 4) for tag in range(1, 8)}
    with forward.open("rb") as inp, reverse.open("xb") as out:
        out.write(inp.read(104))
        while header := inp.read(16):
            tag, size = struct.unpack("<QQ", header)
            out.write(header)
            if tag not in stride:
                out.write(inp.read(size))
                continue
            start = inp.tell()
            width = stride[tag]
            for end in range(size, 0, -(1 << 20)):
                lo = max(0, end - (1 << 20))
                inp.seek(start + lo)
                values = inp.read(end - lo)
                if tag == 1 and set(values) - {17, 33, 49}:
                    raise ValueError("transformation includes an unsupported opcode")
                dtype = "u1" if width == 1 else "<u4"
                out.write(np.frombuffer(values, dtype=dtype)[::-1].tobytes())
            inp.seek(start + size)


def load_roundtrip(forward, reverse):
    circuits = tuple(km.Circuit.from_file(path, format="kmb") for path in (forward, reverse))
    if any(circuit.num_qubits != 889 for circuit in circuits):
        raise ValueError("width mismatch")
    return circuits


def replay_roundtrip(circuits, syndrome, expected, measurement):
    wires = km.array([km.q(i) for i in range(889)])
    values = official.to_bits(syndrome, 12)
    values = np.pad(values, ((0, 889 - len(values)), (0, 0)))
    observations = []
    for circuit, wanted in zip(circuits, (expected, syndrome), strict=True):
        sim = km.Simulator(batch_size=256, counting_operations=True, seed=measurement)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(wires, values)
        sim.do(circuit)
        values = sim.read_across_shots(wires)
        reference = official.to_bits(wanted, 12)
        observation = dict(
            value_mismatches=int(np.any(values[:len(reference)] != reference, axis=0).sum()),
            ancilla_mismatches=int(np.any(values[len(reference):], axis=0).sum()),
            phase_mismatches=int(sim.read_phase_flipped_across_shots().sum()),
            executed_paid=int(sim.operation_statistics().num_toffoli_like),
        )
        if any(observation[k] for k in ("value_mismatches", "ancilla_mismatches", "phase_mismatches")):
            raise ValueError((measurement, observation))
        observations.append(observation)
    return observations


def check(forward, reverse, batches, pairs, continuation):
    circuits = load_roundtrip(forward, reverse)
    result = {}
    for name, pin, salt in (
        ("paired", BASE_SHA, ""),
        ("default-inputs-of-parent", PARENT, ""),
        ("notebook-inputs-of-parent", PARENT, "notebook-verification"),
    ):
        stats = []
        for start, sample, measurement in seed_pairs(pin, salt, batches):
            syndrome, mask, expected_phase = ordinary(sample)
            expected, singular = heads(syndrome, pairs)
            if continuation:
                expected = append_continuation(expected)
            observations = replay_roundtrip(circuits, syndrome, expected, measurement)
            stats.append(dict(start=start, sample_seed=str(sample), measurement_seed=str(measurement),
                              input_sha256=digest_array(syndrome.astype("<u2"), mask.astype("<u2"), expected_phase),
                              lanes=len(syndrome), zero_leading_nonzero_tail=int(singular.sum()),
                              forward=observations[0], inverse=observations[1]))
        result[name] = stats
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("forward", type=Path)
    parser.add_argument("inverse", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--pairs", type=int, default=34)
    parser.add_argument("--batches", type=int, default=1)
    parser.add_argument("--continuation", action="store_true")
    args = parser.parse_args()
    if args.continuation and args.pairs != 34:
        parser.error("continuation requires all 34 pairs")
    if not args.inverse.exists():
        reverse_tape(args.forward, args.inverse)
    details = check(args.forward, args.inverse, args.batches, args.pairs, args.continuation)
    for name, path in (("forward_sha256", args.forward), ("inverse_sha256", args.inverse)):
        with path.open("rb") as stream:
            details[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    args.receipt.write_text(json.dumps(details, indent=2) + "\n", encoding="utf-8")
