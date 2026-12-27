"""Build and audit 22Q absolute phase circuits, one for six 16-bit charts.
Only recomposition of full input space would meet the full oracle contract.
"""

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import kickmix as km
import numpy as np

from parity_audit import audit as independent

CHART = 65536
MASK = (1 << 64) - 1


def emit(row, file):
    terms = dict(row["signed_ticks_2m62"])
    assert 0 in terms and len(terms) == row["k"]
    cb = km.CircuitBuilder()
    q = list(cb.create_quantum_register(22, "x"))
    # W_m=(-1)^{m.x}=1-2*(m.x mod 2). q21=1 across each chart.
    cb.z_pow(q[21], Fraction(sum(terms.values()), 1 << 61))
    terms.pop(0)
    # Walk parity masks on one pivot with the remaining controls unchanged.
    remaining = set(terms)

    # Order pivots by the extra travel needed beyond one CX per new mask.
    def walk(i):
        seed = 1 << i
        left = {m for m in remaining if m & seed}
        current = seed
        total = 0
        while left:
            to = min(left, key=lambda m: ((m ^ current).bit_count(), m))
            total += (to ^ current).bit_count()
            left.remove(to)
            current = to
        return total + (current ^ seed).bit_count()

    while remaining:

        def key(i, remaining=remaining):
            count = sum((m >> i) & 1 for m in remaining)
            return ((walk(i) + 1) / count if count else 1e6, -count, i)

        i = min(range(19), key=key)
        seed = 1 << i
        left = {m for m in remaining if m & seed}
        remaining -= left
        current = seed
        while left or current != seed:
            to = (
                min(left, key=lambda m: ((current ^ m).bit_count(), m))
                if left
                else seed
            )
            diff = current ^ to
            assert not (diff & seed)
            while diff:
                bit = diff & -diff
                cb.cx(q[bit.bit_length() - 1], q[i])
                diff ^= bit
            current = to
            if to in left:
                cb.z_pow(q[i], Fraction(-terms[to], 1 << 60))
                left.remove(to)
    c = cb.finish_circuit()
    c.to_file(str(file), format="kmb")


def audit(j, count, file):
    N = count * CHART
    c = km.Circuit.from_file(str(file), format="kmb")
    assert c.num_qubits == 22
    ops = [line.split()[0] for line in str(c).splitlines()]
    assert set(ops) <= {"REGISTER", "APPEND_TO_REGISTER", "CX", "Z_POW"}
    start = (1 << 21) + j * CHART
    worst = (0, 1, 0)
    min_margin = 1 << 64
    nrot = 0
    batch = 2048
    sim = km.Simulator(batch_size=batch, counting_operations=True, seed=71)
    sim.use_same_registers_as(c)
    for a in range(start, start + N, batch):
        xs = np.arange(a, a + batch, dtype=np.uint64)
        raw = ((xs[None, :] >> np.arange(22, dtype=np.uint64)[:, None]) & 1).astype(
            bool
        )
        sim.clear_for_shot()
        sim.write_across_shots("x", raw)
        sim.do(c)
        assert np.array_equal(sim.read_across_shots("x"), raw)
        for t, x in enumerate(range(a, a + batch)):
            r = math.isqrt((1 << 130) // x)
            angle = sim.read_shot_phase(t)
            num, den = angle.as_integer_ratio()
            got = (((num << 64) // den + 1) // 2) & MASK
            d = (got - ((r + 1) // 2)) & MASK
            err, tol = min(d, (-d) & MASK), r >> 25
            assert err < tol, (x, err, tol)
            min_margin = min(min_margin, tol - err)
            if err * worst[1] > worst[0] * tol:
                worst = (err, tol, x)
    stats = sim.operation_statistics()
    assert stats.num_toffoli_like == 0
    nrot = ops.count("Z_POW")
    assert stats.num_z_pow(min_clifford_hierarchy_level=4) in (nrot * batch, nrot * N)
    eps = math.pi * (min_margin / (1 << 64)) / nrot
    estimate = 22 * nrot * (0.56 * math.log2(1 / eps) + 5.3) / 4
    return {
        "segments": list(range(j, j + count)),
        "domain": [start, start + N - 1],
        "fixed_exponent": 21,
        "verification": "Kickmix native, restricted range only",
        "qubits": c.num_qubits,
        "rotations": nrot,
        "paid": 0,
        "cx": ops.count("CX"),
        "ops": len(c),
        "verified_inputs": N,
        "input_mismatches": 0,
        "phase_errors": 0,
        "external_phase_correction": 0,
        "worst_error_over_tol": worst[0] / worst[1],
        "worst_x": worst[2],
        "min_margin_2m64": min_margin,
        "estimated_chart_cost": estimate,
        "sha256": hashlib.sha256(file.read_bytes()).hexdigest(),
    }


CASES = {
    "first": "0_3_shared_158",
    "second": "3_3_shared_152",
    "plain": "0_6_plain_281",
    "joint": "0_6_shared_269",
    "fewest": "0_6_shared_264",
}


def main():
    if not __debug__:
        raise RuntimeError("enable Python assertions")
    rows = {}
    angles = {}
    for name in ["original", *CASES]:
        if name == "original":
            row = json.loads(Path("../joint/fit_0_159.json").read_text())
            file = Path("../joint/joint.kmb")
            j, count = 0, 3
        else:
            row = json.loads(Path(f"coeff/{CASES[name]}.json").read_text())
            j, count = row["first"], row["count"]
            file = Path(f"{name}.kmb")
            emit(row, file)
        result = audit(j, count, file)
        check = independent(file, j, count)
        for key in (
            "sha256",
            "domain",
            "worst_x",
            "worst_error_over_tol",
            "min_margin_2m64",
            "qubits",
            "paid",
        ):
            assert check[key] == result[key], (name, key)
        assert check["gate_counts"]["rotation"] == result["rotations"] == row["k"]
        assert check["failures"] == 0 and math.isclose(
            result["estimated_chart_cost"],
            check["estimated_chart_cost"],
            abs_tol=1e-7,
            rel_tol=0,
        )
        if name == "original":
            old = json.loads(Path("../joint/result.json").read_text())[0]
            for key in [
                "sha256",
                "rotations",
                "paid",
                "ops",
                "estimated_chart_cost",
                "worst_x",
                "min_margin_2m64",
            ]:
                assert result[key] == old[key]
        result["rotation_eps"] = check["rotation_eps"]
        result["min_margin_turns"] = check["min_margin_2m64"] / 2**64
        rows[name] = result
        angles[name] = dict(row["signed_ticks_2m62"])
        Path("receipts", name + ".json").write_text(json.dumps(check, indent=2) + "\n")
        print(
            name,
            result["rotations"],
            result["estimated_chart_cost"],
            result["worst_error_over_tol"],
            result["min_margin_turns"],
            flush=True,
        )

    def overlap(l, r):
        a, b = angles[l], angles[r]
        shared = set(a) & set(b)
        return {
            "left": l,
            "right": r,
            "common": len(shared),
            "same_ticks": sum(a[m] == b[m] for m in shared),
            "left_only": len(set(a) - set(b)),
            "right_only": len(set(b) - set(a)),
            "common_nonconstant": len(shared - {0}),
        }

    pairs = [
        ("original", "second"),
        ("first", "second"),
        ("original", "joint"),
        ("first", "joint"),
        ("second", "joint"),
    ]
    report = {"results": rows, "masks": [overlap(a, b) for a, b in pairs]}
    Path("results.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report["masks"])


if __name__ == "__main__":
    main()
