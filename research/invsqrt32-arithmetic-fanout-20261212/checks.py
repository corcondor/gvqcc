"""Inspect stored verification receipts using just the Python standard library."""

import hashlib
import json
import math
from pathlib import Path

root = Path(__file__).resolve().parent


def sha(f):
    return hashlib.sha256((root / f).read_bytes()).hexdigest()


def data(f):
    return json.loads((root / f).read_text())


def check(f, file, n, q, r):
    v = data(f)
    assert v["status"] == "PASS"
    assert v["verified_shots"] == 3133452 * n and v["num_qubits"] == q
    if file:
        assert sha(file) == v["circuit_sha256"]
    assert v["rotation_count"] == r and v["worst_error_over_tolerance"] <= 1
    calc = (
        v["toffoli_count"]
        + (v["t_count"] + r * (0.56 * math.log2(1 / v["rotation_eps"]) + 5.3)) / 4
    )
    assert abs(q * calc - v["score"]) < 1e-7
    print(f, round(q * calc, 5))
    return v


if __name__ == "__main__":
    for line in (root / "SHA256SUMS").read_text().splitlines():
        h, f = line.split(None, 1)
        assert sha(f) == h, f
    for salt in ("default", "notebook"):
        prev = check(f"receipts/previous_{salt}.json", None, 64, 36, 32)
        par = check(f"receipts/parent_{salt}.json", None, 64, 36, 33)
        ref = check(
            f"integrated/{salt}64.json", "integrated/reference33.kmb", 64, 36, 33
        )
        shared = check(f"verification/{salt}.json", "invsqrt.kmb", 64, 36, 32)
        comb = check(
            f"integrated/verification/{salt}.json", "integrated/invsqrt.kmb", 64, 36, 32
        )
        assert ref["score"] < comb["score"] < shared["score"] < prev["score"]
        assert par["rotation_eps"] == ref["rotation_eps"]
        assert shared["rotation_eps"] == comb["rotation_eps"]
        assert (
            round((comb["rotation_eps"] * 32 / math.pi) * 2**64)
            == data("receipts/scan.json")["checks"]["shared"]["min_ticks"]
        )
    for which, audit, cost in [
        ("folded", "receipts/folded_audit.json", 62.25),
        ("one", "audit.json", 62.25),
        ("separate", "receipts/separate_audit.json", 63.25),
    ]:
        v = check("receipts/" + which + ".json", None, 1, 36, 32)
        a = data(audit)
        assert v["circuit_sha256"] == a["circuit_sha256"]
        assert a["status"] == "PASS" and a["expected_added_paid"] == cost
        assert all(
            b[k] == 0
            for b in a["branches"]
            for k in ["selector_mismatches", "residual_sign_inputs", "unrestored_wires"]
        )
    check("receipts/extra.json", None, 1, 37, 33)
    assert (
        data("audit.json")["selector_little_bit_sha256"]
        == data("receipts/separate_audit.json")["selector_little_bit_sha256"]
    )
    assert (
        data("integrated/selector.json")["child_sha256"]
        == data("integrated/phases.json")["parent_sha256"]
    )
    assert data("integrated/phases.json")["child_sha256"] == sha(
        "integrated/invsqrt.kmb"
    )
    print("Checks passed")
