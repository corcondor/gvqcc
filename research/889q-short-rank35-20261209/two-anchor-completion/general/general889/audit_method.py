"""Compare the two Native KMBs on their common inputs and audit CPU coverage."""
import argparse
import json
from pathlib import Path

import numpy as np


def read_rows(path):
    with path.open(encoding="utf-8") as stream:
        return [json.loads(line) for line in stream]


def paired_phase_errors(reference, residual):
    errors = []
    keys = (
        "start", "sample_seed", "measurement_seed", "input_sha256",
        "value_bits", "raw_phase_bits", "error_bits",
    )
    for baseline, candidate in zip(read_rows(reference), read_rows(residual), strict=True):
        if any(baseline[key] != candidate[key] for key in keys):
            raise ValueError(f"Native rows disagree at shot {baseline['start']}")
        if baseline["value"] or candidate["value"]:
            raise ValueError("value error in the paired panel")
        mask = np.frombuffer(bytes.fromhex(baseline["error_bits"]), dtype=np.uint8)
        errors.append(np.unpackbits(mask, bitorder="little").astype(bool))
    return np.concatenate(errors)


def audit(reference, residual, boundary):
    wrong = paired_phase_errors(reference, residual)
    # complete.cpp writes nine words per lane, with word six holding the
    # determinant when the genuine two-direction boundary solve is required.
    general = np.fromfile(boundary, dtype="<u2").reshape(-1, 9)[:, 6] != 0
    if len(general) != len(wrong):
        raise ValueError("CPU and Native panel sizes disagree")
    return {
        "matched_native_shots": len(wrong),
        "native_phase_errors_on_both_circuits": int(wrong.sum()),
        "cpu_two_direction_solves": int(general.sum()),
        "native_errors_on_cpu_two_direction_solves": int((wrong & general).sum()),
        "native_errors_on_other_cpu_cases": int((wrong & ~general).sum()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("residual", type=Path)
    parser.add_argument("cpu_boundary", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.parent, args.residual, args.cpu_boundary), indent=2))
