"""Check every trace-zero right-hand side on independently scaled quadratics."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from replay_projected_cf import mul, load_roundtrip, replay_roundtrip, reverse_tape


def check(forward, reverse):
    circuits = load_roundtrip(forward, reverse)
    records = []
    for panel, seed in enumerate((202612094412, 202612094413)):
        rng = np.random.default_rng(seed)
        scales = rng.integers(1, 4096, size=2048, dtype="<u2").reshape(-1, 256)
        representatives = np.arange(0, 4096, 2, dtype="<u2").reshape(-1, 256)
        for index, (a, z) in enumerate(zip(scales, representatives, strict=True)):
            b = mul(mul(a, a), mul(z, z) ^ z)
            first = mul(a, z)
            points = np.column_stack((a, b))
            expected = np.column_stack((a, b, first, first ^ a))
            measurement = seed * 16 + index
            counts = replay_roundtrip(circuits, points, expected, measurement)
            records.append(dict(panel=panel, measurement_seed=measurement, shots=256,
                                forward=counts[0], inverse=counts[1]))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("forward", type=Path)
    parser.add_argument("inverse", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if not args.inverse.exists():
        reverse_tape(args.forward, args.inverse)
    records = check(args.forward, args.inverse)
    result = dict(qubits=889, shots=sum(item["shots"] for item in records),
                  forward_sha256=hashlib.sha256(args.forward.read_bytes()).hexdigest(),
                  inverse_sha256=hashlib.sha256(args.inverse.read_bytes()).hexdigest(), records=records)
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
