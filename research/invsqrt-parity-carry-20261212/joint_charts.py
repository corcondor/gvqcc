"""Two raw-input charts, one delta lookup and one product-free phase circuit."""

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

import kickmix as km
import numpy as np

from carry_phase import (
    SOURCE, bilinear, carry_into, difference_lookup, dirty_mcx, integrated, params, sources,
)


CHARTS = (1, 2)
EXPONENT = 21
FRACTION_BITS = 20
DELTA_WIDTH = 13
LOCAL = np.arange(65536, dtype=np.int64)
SIGNED = LOCAL - 32768


def shared_table():
    fits = {p["j"]: p for p in json.loads((SOURCE / "guard_fit.json").read_text()) if p["p"] == 1}
    first, second = (fits[j] for j in CHARTS)
    assert first["slopes"] == [[1, 3], [-1, 7], [1, 9]]
    assert second["slopes"] == [[1, 3], [-1, 6]]
    assert all(p["r"] == 6 and p["F"] == FRACTION_BITS and p["w"] == DELTA_WIDTH
               for p in (first, second))
    common, address = first["slopes"], LOCAL >> 10
    tables = [first["table"], [v - 10*(h-32) for h,v in enumerate(second["table"])]]
    low = ((LOCAL >> 6) & 1) + ((LOCAL >> 7) & 1) + 2*((LOCAL >> 8) & 1) + 5*((LOCAL >> 9) & 1)
    for chart, table, ref in zip(CHARTS, tables, (first, second), strict=True):
        value = sum(s*(SIGNED >> k) for s,k in common) + np.take(table, address)
        if chart == 2:
            value -= low
        expected = sum(s*(SIGNED >> k) for s,k in ref["slopes"]) + np.take(ref["table"], address)
        assert np.array_equal(value, expected)
    return common, tables


class Gates:
    """Only involutions, so the short correction can be run in either direction."""

    def __init__(self):
        self.ops = []

    def cx(self, a, b):
        self.ops.append(("cx", a, b))

    def ccx(self, a, b, c):
        self.ops.append(("ccx", a, b, c))


def low_correction(x, label, work):
    a, b, c, d = x[6:10]
    g = Gates()
    if len(work) == 4:
        p, q, r, s = work
        dirty = x[0]
        g.cx(b, a)
        g.cx(d, a)
        g.ccx(label, a, p)
        g.cx(d, a)
        g.cx(b, a)
        g.ccx(label, c, q)
        g.ccx(label, d, r)
        # The remaining output bits depend linearly on the majority k.
        # Borrow a dirty bit, then XOR the actions before and after toggling k.
        for _ in range(2):
            g.ccx(label, dirty, q)
            dirty_mcx(g, (label, dirty, c), r, x[1:2])
            dirty_mcx(g, (label, dirty, c, d), s, x[1:3])
            carry_into(g, a, b, d, dirty)
        return list(work), None, g.ops

    p, q, r, t, k = work

    def triple(first, second, third, target):
        dirty_mcx(g, (first, second, third), target, x[:1])

    carry_into(g, a, b, d, k)
    g.cx(b, a)
    g.cx(d, a)
    g.ccx(label, a, p)
    g.cx(d, a)
    g.cx(b, a)
    g.cx(k, c)
    g.ccx(label, c, q)
    g.cx(k, c)
    g.ccx(k, c, t)
    g.cx(t, d)
    g.ccx(label, d, r)
    g.cx(t, d)
    carry_into(g, a, b, d, k)
    triple(d, label, t, k)
    # t = c*maj(a,b,d). Erase it with a dirty 3-control-X.
    g.cx(a, b)
    g.cx(a, d)
    g.ccx(c, a, t)
    triple(c, b, d, t)
    g.cx(a, d)
    g.cx(a, b)
    return [p, q, r, k], t, g.ops


def change_delta(cb, x, label, dst, work, subtract):
    correction, idle, gates = low_correction(x, label, work)
    for op, *args in gates:
        getattr(cb, op)(*args)
    if idle is not None:
        cb.free(idle)
    borrowed = x[:len(dst)-len(correction)]
    padded = integrated.ar(correction + borrowed)
    high = integrated.ar(dst[len(correction):])
    if subtract:
        cb.iadd(integrated.ar(borrowed), target=high)
        cb.isub(padded, target=integrated.ar(dst))
    else:
        cb.iadd(padded, target=integrated.ar(dst))
        cb.isub(integrated.ar(borrowed), target=high)
    if idle is not None:
        assert cb.alloc_qubits(1)[0] == idle
    for op, *args in reversed(gates):
        getattr(cb, op)(*args)


def build(width):
    slopes, tables = shared_table()
    cb = km.CircuitBuilder()
    cb.set_max_qubits(width)
    x = list(cb.alloc_qubits(22))
    dst = [x[16]] + list(cb.alloc_qubits(12))
    work = list(x[18:22]) + list(cb.alloc_qubits(width-34))
    borrow = x[:1] if width == 34 else ()
    coin = cb.alloc_bits(1)[0]
    label = x[17]
    # On charts 1 and 2, x[16] XOR x[17] = 1 and the high bits are known.
    cb.cx(label, x[16])
    cb.x(x[16])
    cb.x(x[21])
    base = -sum(sign * (1 << (15-k)) for sign, k in slopes)
    table = [(t + base) & ((1 << DELTA_WIDTH)-1) for row in tables for t in row]
    address = [label] + list(reversed(x[10:16]))
    difference_lookup(cb, address, dst, work, table, coin, borrow)
    cb.free(integrated.ar(work))
    for sign, k in slopes:
        integrated.add_unsigned(cb, x, dst, k, sign)
    assert set(cb.alloc_qubits(len(work))) == set(work)
    change_delta(cb, x, label, dst, work, subtract=True)

    d = list(x[:16])
    cb.x(d[15])
    linear, off, counts = bilinear(cb, d, dst, FRACTION_BITS, 12, work, coin)
    _, first = params(1, CHARTS[0])
    _, second = params(1, CHARTS[1])
    # Once the chart label is live, its affine and bilinear phase terms
    # supply the actual A0/A1 differences without a second phase kernel.
    phase_scale = Fraction(2)**-10
    relative_a0 = 2 * phase_scale * (Fraction(second[0]) - Fraction(first[0]))
    da1 = Fraction(second[1]) - Fraction(first[1])
    for k, q in enumerate(d):
        signed_weight = phase_scale * Fraction(2)**(k-21) * (-1 if k == 15 else 1)
        linear[k] += signed_weight * (2 * Fraction(first[1]) + da1)
        relative_a0 += signed_weight * da1
        cb.cx(label, q)
        cb.z_pow(q, -signed_weight*da1)
        cb.cx(label, q)
    for q, angle in zip(d + dst, linear):
        if angle:
            cb.z_pow(q, angle)
    cb.x(d[15])
    cb.z_pow(label, relative_a0)

    change_delta(cb, x, label, dst, work, subtract=False)
    cb.free(integrated.ar(work))
    for sign, k in reversed(slopes):
        integrated.add_unsigned(cb, x, dst, k, -sign)
    assert set(cb.alloc_qubits(len(work))) == set(work)
    difference_lookup(cb, address, dst, work, table, coin, borrow)
    cb.x(x[21])
    # The leading bit is a physical one on the admitted charts.
    cb.z_pow(x[21], 2 * (Fraction(first[0])*phase_scale + off))
    cb.x(x[16])
    cb.cx(label, x[16])
    circuit = cb.finish_circuit()
    register = km.CircuitBuilder()
    register.create_quantum_register(22, "x")
    return km.Circuit(str(register.finish_circuit()) + "\n" + str(circuit)), counts


def verify(c, parents):
    q = [km.q(i) for i in range(c.num_qubits)]
    stats_by_shot = set()
    checks = []
    for j in CHARTS:
        base = (1 << EXPONENT) + (j << 16)
        reference = 1 / np.sqrt(base + LOCAL)
        tol = reference * 2.**-24
        parent, offset = parents[j]
        parent_q = [km.q(i) for i in range(34)]
        for seed in (37, 217):
            peak, margin = 0., 1.
            for lo in range(0, 65536, 1024):
                data = [sum(((x >> i) & 1) << k for k,x in enumerate(range(base+lo,base+lo+1024)))
                        for i in range(c.num_qubits)]
                sim = km.Simulator(batch_size=1024, counting_operations=True, seed=seed+lo)
                sim.use_same_registers_as(c)
                sim.write_across_shots(q, data)
                sim.do(c)
                assert list(sim.read_across_shots(q, out=int)) == data
                old = km.Simulator(batch_size=1024, seed=seed+lo)
                old.use_same_registers_as(parent)
                old.write_across_shots(parent_q, data[:34])
                old.do(parent)
                stats = sim.operation_statistics()
                assert stats.num_t_like == 0
                stats_by_shot.add((stats.num_toffoli_like / 1024,
                                   stats.num_z_pow(min_clifford_hierarchy_level=4) / 1024,
                                   dict(stats).get("HMR", 0) / 1024))
                for i in range(1024):
                    absolute = (sim.read_shot_phase(i)/2) % 1
                    expected = (old.read_shot_phase(i)/2+offset) % 1
                    assert absolute == expected, (base+lo+i, seed, absolute, expected, float(absolute-expected))
                    actual = float(absolute)
                    diff = abs(reference[lo+i] - actual)
                    assert diff <= tol[lo+i], (base+lo+i, actual, reference[lo+i])
                    peak = max(peak, diff/tol[lo+i])
                    margin = min(margin, tol[lo+i]-diff)
            checks.append(dict(chart=j, seed=seed, x_start=base, shots=65536,
                               maximum_ratio=peak, margin_turns=margin, phase_errors=0, restore_errors=0))
    assert len(stats_by_shot) == 1
    paid, rotations, hmr = stats_by_shot.pop()
    eps = math.pi * min(m["margin_turns"] for m in checks) / rotations
    cost = c.num_qubits * (paid + rotations * (.56*math.log2(1/eps)+5.3)/4)
    return dict(checks=checks, paid=paid, fine_rotations=rotations, hmr=hmr, synthesis_epsilon=eps,
                cost_in_scope=cost, q=c.num_qubits, ops=len(c))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--width", type=int, choices=(34, 35), default=35)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    parents = {}
    for name, raw, receipt in sources():
        chart = receipt["params"]["j"]
        if chart in CHARTS and receipt["method"] == "tree":
            assert receipt["cut"] == 12
            path = args.out / name
            path.write_bytes(raw)
            parents[chart] = km.Circuit.from_file(str(path)), Fraction(receipt["global_turns"])
    circuit, counts = build(args.width)
    path = args.out / f"e21_charts_1_2_{args.width}q.kmb"
    circuit.to_file(str(path), "kmb")
    replay = verify(km.Circuit.from_file(str(path)), parents)
    replay.update(raw_kmb=path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  phase_compression=counts)
    (args.out / f"joint_replay_{args.width}q.json").write_text(json.dumps(replay, indent=2)+"\n")
    print(json.dumps(replay), flush=True)
