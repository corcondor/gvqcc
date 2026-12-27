"""Rebuild every variant, check pinned bytes, and optionally audit the output."""

import argparse
import json
import tempfile
from pathlib import Path

from oracle import build


def check():
    if not __debug__:
        raise RuntimeError("checks require assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    opt = parser.parse_args()
    root = Path(__file__).resolve().parent
    receipts = root / "receipts"
    with tempfile.TemporaryDirectory() as tmp:
        for method in ("initial", "cubic", "planes", "streamed", "reduced", "fused"):
            dest = Path(tmp) / method
            observed = build(method, dest)
            one = json.loads((receipts / (method + ".1.json")).read_text())
            assert one["status"] == "PASS" and one["verified_shots"] == 3133452
            assert observed["qubits"] == one["num_qubits"] == 36
            assert observed["ops"] == one["num_ops"]
            assert observed["sha256"] == one["circuit_sha256"]
            if method == "fused":
                assert (
                    dest.with_suffix(".kmb").read_bytes()
                    == (root / "invsqrt.kmb").read_bytes()
                )
            for full in receipts.glob(method + ".full*.json"):
                result = json.loads(full.read_text())
                assert result["verified_shots"] == 200540928
                for k in [
                    "status",
                    "circuit_sha256",
                    "num_ops",
                    "num_qubits",
                    "worst_x",
                    "worst_error_over_tolerance",
                    "toffoli_count",
                    "rotation_count",
                    "score",
                ]:
                    assert result[k] == one[k], (full, k)
    if opt.audit:
        from audit import verify

        assert verify(root / "invsqrt.kmb") == json.loads(
            (receipts / "audit.json").read_text()
        )
    print("All requested checks passed.")


if __name__ == "__main__":
    check()
