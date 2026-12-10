"""Summarize matched Native measurements without losing overlapping error flags."""
import argparse
import json
from pathlib import Path


def rows(path):
    return [json.loads(row) for row in path.read_text(encoding="utf-8").splitlines()]


def packed(row, field):
    return int.from_bytes(bytes.fromhex(row[field]), "little")


def lane_ids(bits):
    return [lane for lane in range(256) if bits >> lane & 1]


def compare(parent, candidate):
    output = []
    for before, after in zip(rows(parent), rows(candidate), strict=True):
        for field in ("label", "sample_seed", "measurement_seed", "input_sha256"):
            if before[field] != after[field]:
                raise ValueError(f"paired input differs in {field}")
        old = packed(before, "error_bits")
        new = packed(after, "error_bits")
        output.append(dict(label=before["label"], shots=256, sample_seed=before["sample_seed"],
            measurement_seed=before["measurement_seed"], input_sha256=before["input_sha256"],
            parent_paid=before["paid"], candidate_paid=after["paid"],
            paid_saved=before["paid"]-after["paid"], parent_value_errors=before["value"],
            candidate_value_errors=after["value"], parent_phase_errors=before["phase"],
            candidate_phase_errors=after["phase"], parent_mask_errors=before["mask"],
            candidate_mask_errors=after["mask"], parent_ancilla_errors=before["ancilla"],
            candidate_ancilla_errors=after["ancilla"], introduced=lane_ids(new & ~old),
            corrected=lane_ids(old & ~new), phase_delta=lane_ids(packed(before, "raw_phase_bits") ^
                                                                packed(after, "raw_phase_bits"))))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "candidate", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.parent, args.candidate), indent=2)+"\n", encoding="utf-8")
