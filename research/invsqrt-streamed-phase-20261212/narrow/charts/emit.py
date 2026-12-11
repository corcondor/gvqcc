"""Build and audit 22Q absolute phase circuits, one per fixed 16-bit chart.
Only recomposition of full input space would meet the full oracle contract.
"""

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import kickmix as km
import numpy as np

N = 65536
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
    for i in range(16):
        seed = 1 << i
        left = {m for m in terms if m & -m == seed}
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


def audit(j, file):
    c = km.Circuit.from_file(str(file), format="kmb")
    assert c.num_qubits == 22
    ops = [line.split()[0] for line in str(c).splitlines()]
    assert set(ops) <= {"REGISTER", "APPEND_TO_REGISTER", "CX", "Z_POW"}
    start = (1 << 21) + j * N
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
        "segment": j,
        "domain": [start, start + N - 1],
        "fixed_exponent": 21,
        "verification": "Kickmix native, fixed chart only",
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


def run(prefix, key):
    output = []
    for j in range(3):
        files = sorted(Path(".").glob(f"fit_{j}_*.json"))
        row = min([json.loads(f.read_text()) for f in files], key=lambda v: v[key])
        assert row["j"] == j
        dest = Path(f"{prefix}walsh_j{j}.kmb")
        emit(row, dest)
        output.append(audit(j, dest))
        print(output[-1], flush=True)
    Path(prefix + "result.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    run("", "approx_cost")
    run("fewest_", "k")
