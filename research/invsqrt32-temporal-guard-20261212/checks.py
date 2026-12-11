"""Run with standard Python only from the directory of this script."""

import hashlib, json, math
from pathlib import Path

if not __debug__:
    raise RuntimeError("Do not use -O")


def digest(name):
    return hashlib.sha256(Path(name).read_bytes()).hexdigest()


def load(name):
    return json.loads(Path(name + ".json").read_text())


for line in Path("SHA256SUMS").read_text().splitlines():
    sha, path = line.split("  ", 1)
    assert digest(path) == sha, path
new = digest("invsqrt.kmb")
assert new == load("receipts/time_scan")["sha256"]
for variant, receipt in [("bridge", "one"), ("folded", "folded")]:
    a = load("receipts/" + variant + "_audit")
    b = load("receipts/" + receipt)
    assert (
        b["circuit_sha256"] == a["circuit_sha256"]
        and b["status"] == a["status"] == "PASS"
    )
    assert b["verified_shots"] == 3133452 and a["expected_added_paid"] == 72.5
    assert a["plan_sha256"] == digest("plan.json")
    assert (
        a["selector_little_bit_sha256"]
        == load("receipts/bridge_audit")["selector_little_bit_sha256"]
    )
for salt in ("default", "notebook"):
    p = load("receipts/parent_" + salt)
    u = load("receipts/previous_" + salt)
    b = load("verification/" + salt)
    for q, r, sha in [
        (p, 33, load("receipts/bridge_audit")["parent_sha256"]),
        (u, 32, "38532eefea5d8f8b74a7418c7b0d2b09bbe605efc49db848721152c8de67521b"),
        (b, 32, new),
    ]:
        assert (
            q["circuit_sha256"] == sha
            and q["rotation_count"] == r
            and q["verified_shots"] == 3133452 * 64
        )
        assert (
            q["status"] == "PASS"
            and q["num_qubits"] == 36
            and q["worst_error_over_tolerance"] <= 1
        )
        synthesis = r * (0.56 * math.log2(1 / q["rotation_eps"]) + 5.3)
        assert math.isclose(
            q["score"],
            36 * (q["toffoli_count"] + (synthesis + q["t_count"]) / 4),
            abs_tol=1e-7,
        )
    m = load("receipts/time_scan")["checks"]["actual"]["min_ticks"]
    assert math.isclose(b["rotation_eps"] * 32 / math.pi, m / 2**64, rel_tol=1e-12)
    assert b["worst_x"] == 484 and p["score"] < b["score"] < u["score"]
    print(
        salt,
        "parent, previous 32, new 32, saving",
        p["score"],
        u["score"],
        b["score"],
        u["score"] - b["score"],
    )
