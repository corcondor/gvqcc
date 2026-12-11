"""Use clean chart workspace for equal-angle parity carries in the connected circuit."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import tarfile

import kickmix as km
import numpy as np
import zstandard


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "invsqrt-cubic-delta-connected-20261212"
sys.path.extend((str(SOURCE), str(HERE.parent / "invsqrt-cubic-phase-no-product-20261212")))
import integrated
from product_phase import params


def carry_into(cb, a, b, c, scratch):
    # carry = a xor ((a xor b) and (a xor c)).
    cb.cx(a, b)
    cb.cx(a, c)
    cb.ccx(b, c, scratch)
    cb.cx(a, scratch)
    cb.cx(a, c)
    cb.cx(a, b)


def drop_carry(cb, a, b, c, scratch, coin):
    cb.cx(a, scratch)
    cb.cx(a, b)
    cb.cx(a, c)
    integrated.unand(cb, b, c, scratch, coin)
    cb.cx(a, c)
    cb.cx(a, b)


def stream_weight(cb, inputs, angle, scratch, coin):
    remaining = list(inputs)
    parity = []
    while len(remaining) >= 3:
        a, b, c = remaining[-3:]
        carry_into(cb, a, b, c, scratch)
        cb.z_pow(scratch, 2 * angle)
        drop_carry(cb, a, b, c, scratch, coin)
        cb.cx(b, a)
        cb.cx(c, a)
        parity.append((a, b, c))
        remaining[-3:] = [a]
    for q in remaining:
        cb.z_pow(q, angle)
    for a, b, c in reversed(parity):
        cb.cx(c, a)
        cb.cx(b, a)


def tree_reductions(length, budget):
    tiers = [length]
    used = 0
    for tier in range(budget + 1):
        if tier == len(tiers):
            break
        n = min((tiers[tier] - 1) // 2, budget - used)
        if n:
            tiers[tier] -= 2 * n
            tiers.append(n)
            used += n
    return used


@cache
def schedule(length, budget):
    if length == 0:
        return 0, ()
    best = (-1, ())
    for size in range(length, 0, -1):
        downstream, tail = schedule(length - size, budget)
        stream = (size - 1) // 2
        tree = tree_reductions(size, budget)
        reductions = max(stream, tree)
        if reductions + downstream > best[0]:
            best = reductions + downstream, ((size, tree > stream),) + tail
    return best


def tree_weight(cb, inputs, angle, workspace, coin):
    tiers = [list(inputs)]
    history = []
    for tier in tiers:
        carries = []
        while len(tier) >= 3 and len(history) < len(workspace):
            a, b, c = tier[-3:]
            scratch = workspace[len(history)]
            carry_into(cb, a, b, c, scratch)
            cb.cx(b, a)
            cb.cx(c, a)
            history.append((a, b, c, scratch))
            tier[-3:] = [a]
            carries.append(scratch)
        if carries:
            tiers.append(carries)
    for level, tier in enumerate(tiers):
        for wire in tier:
            cb.z_pow(wire, (1 << level) * angle)
    for a, b, c, scratch in reversed(history):
        cb.cx(c, a)
        cb.cx(b, a)
        drop_carry(cb, a, b, c, scratch, coin)


def bilinear(cb, d, z, f, cut, workspace, coin, *, exponent=21):
    """Build the connected producer's signed, low-diagonal-linearized phase."""
    c = len(z)
    k = exponent // 2
    linear = [Fraction() for _ in d + z]
    offset = Fraction()
    groups = defaultdict(list)
    for i in range(16):
        for j in range(c):
            weight = Fraction(2)**(i + j - exponent - f - k)
            if (i == 15) ^ (j == c - 1):
                weight = -weight
            linear[i] += weight
            linear[16 + j] += weight
            if i + j < cut:
                offset -= weight / 4
            else:
                groups[-weight].append((d[i], z[j]))
    count = Counter()
    for angle, edges in groups.items():
        # A diagonal is a matching: the parities fit on the z endpoints.
        assert len({a for a, _ in edges}) == len({b for _, b in edges}) == len(edges)
        for a, b in edges:
            cb.cx(a, b)
        reductions, blocks = schedule(len(edges), len(workspace))
        count.update(edges=len(edges), carries=reductions, group_rotations=len(edges)-reductions)
        start = 0
        for size, tree in blocks:
            wires = [b for _, b in edges[start:start+size]]
            if tree:
                tree_weight(cb, wires, angle, workspace, coin)
            else:
                stream_weight(cb, wires, angle, workspace[0], coin)
            start += size
        for a, b in reversed(edges):
            cb.cx(a, b)
    return linear, offset, dict(count)


def phase(cb, d, z, opts, cut, work, coin):
    _, a = params(opts["p"], opts["j"])
    cb.x(d[-1])
    linear, offset, count = bilinear(cb, d, z, opts["F"], cut, work, coin)
    for i in range(16):
        linear[i] += Fraction(a[1]) * Fraction(2)**(1 + i - 21 - 10) * (-1 if i == 15 else 1)
    for q, angle in zip(d + z, linear):
        if angle:
            cb.z_pow(q, angle)
    cb.x(d[-1])
    return offset + Fraction(a[0]) * Fraction(2)**-10, count


def dirty_mcx(cb, controls, target, borrow):
    """Toggle a target with arbitrary-state scratch; return the scratch unchanged."""
    scratch = list(borrow[:len(controls)-2])
    assert len(controls) >= 3 and len(scratch) == len(controls)-2
    assert len(set(list(controls) + [target] + scratch)) == 2*len(controls)-1
    ladder = [(controls[0], controls[1], scratch[0])]
    ladder.extend((scratch[i-1], controls[i+1], scratch[i]) for i in range(1, len(scratch)))
    for gates in (ladder, ladder[1:]):
        for a, b, c in gates:
            cb.ccx(a, b, c)
        cb.ccx(scratch[-1], controls[-1], target)
        for a, b, c in reversed(gates):
            cb.ccx(a, b, c)


def difference_lookup(cb, addr, dst, work, table, coin, borrow=()):
    """Factor common prefix outputs and emit one CCX per differing leaf pair."""
    assert len(table) == 1 << len(addr)
    assert len(work) >= len(addr) - 2 - bool(borrow)

    def add(value, control=None):
        for i, q in enumerate(dst):
            if value >> i & 1:
                if control is None:
                    cb.x(q)
                else:
                    cb.cx(control, q)

    def add_controlled(value, flags):
        targets = [q for i, q in enumerate(dst) if value >> i & 1]
        if not targets:
            return
        if len(flags) == 1:
            add(value, flags[0])
            return
        lead, *tail = targets
        for q in tail:
            cb.cx(lead, q)
        if len(flags) == 2:
            cb.ccx(*flags, lead)
        else:
            dirty_mcx(cb, flags, lead, borrow)
        for q in tail:
            cb.cx(lead, q)

    def visit(depth, selected, words):
        base = words[0]
        add(base, selected)
        if all(v == base for v in words):
            return
        bit = addr[depth]
        prefix = () if selected is None else (selected,)
        if len(words) == 2:
            add_controlled(words[1] ^ base, prefix + (bit,))
            return
        if len(words) == 4 and depth-1 == len(work):
            # With no clean flag left, lower the final two address bits in ANF.
            other = addr[depth+1]
            add_controlled(words[2] ^ base, prefix + (bit,))
            add_controlled(words[1] ^ base, prefix + (other,))
            add_controlled(words[3] ^ words[2] ^ words[1] ^ base, prefix + (bit, other))
            return
        mid = len(words) // 2
        for state, half in enumerate((words[:mid], words[mid:])):
            residual = [v ^ base for v in half]
            if not any(residual):
                continue
            if not state:
                cb.x(bit)
            if all(v == residual[0] for v in residual):
                add_controlled(residual[0], prefix + (bit,))
            elif selected is None:
                visit(depth+1, bit, residual)
            else:
                flag = work[depth-1]
                cb.ccx(selected, bit, flag)
                visit(depth+1, flag, residual)
                integrated.unand(cb, selected, bit, flag, coin)
            if not state:
                cb.x(bit)

    visit(0, None, list(table))


def build(opts, cut, lookup_mode):
    cb = km.CircuitBuilder()
    cb.set_max_qubits(34)
    x = list(cb.alloc_qubits(22))
    new = list(cb.alloc_qubits(12))
    guard = opts["guard"]
    delta = x[16:16+guard] + new
    work = x[16+guard:22]
    coin = cb.alloc_bits(1)[0]
    high = [i for i in range(16, 22) if ((2097152 + opts["j"] * 65536) >> i) & 1]
    for i in high:
        cb.x(x[i])
    base = -sum(s * (1 << (15-k)) for s, k in opts["slopes"])
    table = [(t + base) & ((1 << len(delta)) - 1) for t in opts["table"]]
    addr = list(reversed(x[16-opts["r"]:16]))
    load = difference_lookup if lookup_mode == "difference" else integrated.lookup
    load(cb, addr, delta, work, table, coin)
    cb.free(integrated.ar(work))
    for sign, k in opts["slopes"]:
        integrated.add_unsigned(cb, x, delta, k, sign)
    assert set(cb.alloc_qubits(len(work))) == set(work)
    offset, count = phase(cb, x[:16], delta, opts, cut, work, coin)
    cb.free(integrated.ar(work))
    for sign, k in reversed(opts["slopes"]):
        integrated.add_unsigned(cb, x, delta, k, -sign)
    assert set(cb.alloc_qubits(len(work))) == set(work)
    load(cb, addr, delta, work, table, coin)
    for i in high:
        cb.x(x[i])
    return cb.finish_circuit(), offset, count


def sources():
    receipts = {r["binary"]: r for r in json.loads((SOURCE / "receipt.json").read_text())}
    compressed = (SOURCE / "tapes.tar.zst").read_bytes()
    assert hashlib.sha256(compressed).hexdigest() == (
        "4b46a50429fc47003097d4d9d6a849484bb81f5f222a736327167f2265fabd4c"
    )
    with zstandard.ZstdDecompressor().stream_reader(io.BytesIO(compressed)) as src:
        with tarfile.open(fileobj=src, mode="r|") as archive:
            for entry in archive:
                name = Path(entry.name).name
                if entry.isfile() and name in receipts:
                    raw = archive.extractfile(entry).read()
                    assert hashlib.sha256(raw).hexdigest() == receipts[name]["sha256"]
                    yield name, raw, receipts[name]


def simulate(candidate, parent, opts, offset, original):
    cut, _, _, ref, tol = integrated.expect(opts)
    assert cut == original["cut"]
    assert offset == Fraction(original["global_turns"])
    rs = []
    maximum = 0.0
    margin = 1.0
    q = [km.q(i) for i in range(34)]
    start = original["x_start"]
    for seed in (37, 217):
        paid, rotations, hmr = set(), set(), set()
        for lo in range(0, 65536, 1024):
            data = [sum(((x >> i) & 1) << j for j, x in enumerate(range(start+lo,start+lo+1024)))
                    for i in range(34)]
            sims = []
            for circuit in (parent, candidate):
                sim = km.Simulator(batch_size=1024, counting_operations=True, seed=seed+lo)
                sim.use_same_registers_as(circuit)
                sim.write_across_shots(q, data)
                sim.do(circuit)
                assert list(sim.read_across_shots(q, out=int)) == data
                sims.append(sim)
            stats = sims[1].operation_statistics()
            assert stats.num_t_like == 0
            paid.add(stats.num_toffoli_like / 1024)
            rotations.add(stats.num_z_pow(min_clifford_hierarchy_level=4) / 1024)
            hmr.add(dict(stats).get("HMR", 0) / 1024)
            for i in range(1024):
                old = sims[0].read_shot_phase(i)
                new = sims[1].read_shot_phase(i)
                assert (old - new) % 2 == 0, (start + lo + i, old, new)
                turns = float((new/2 + offset) % 1)
                error = abs(turns - ref[lo+i])
                assert error <= tol[lo+i]
                maximum = max(maximum, error / tol[lo+i])
                margin = min(margin, tol[lo+i] - error)
        assert len(paid) == len(rotations) == len(hmr) == 1
        rs.append(dict(seed=seed, shots=65536, paid=paid.pop(), fine_rotations=rotations.pop(), hmr=hmr.pop(),
                       phase_mismatch=0, raw_x_errors=0, scratch_errors=0))
    row = rs[0]
    epsilon = math.pi * margin / row["fine_rotations"]
    equivalent = row["paid"] + row["fine_rotations"] * (.56 * math.log2(1/epsilon) + 5.3) / 4
    return dict(replay=rs, max_error_over_tolerance=maximum, margin_turns=margin,
                rotation_epsilon=epsilon, cost_in_scope=34 * equivalent)


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    fits = {o["j"]: o for o in json.loads((SOURCE / "guard_fit.json").read_text()) if o["p"] == 1}
    records = []
    source_width = {}
    for name, raw, original in sources():
        source_width[name] = len(raw)
        if original["method"] != "tree":
            continue
        opts = fits[original["params"]["j"]]
        parent_path = out / name
        parent_path.write_bytes(raw)
        parent = km.Circuit.from_file(str(parent_path))
        for mode in ("original", "difference"):
            candidate, off, counts = build(opts, original["cut"], mode)
            name = f'e21_j{opts["j"]}_carry_{mode}.kmb'
            path = out / name
            candidate.to_file(str(path), "kmb")
            candidate = km.Circuit.from_file(str(path))
            assert candidate.num_qubits == 34
            row = simulate(candidate, parent, opts, off, original)
            row.update(chart=opts["j"], lookup=mode, raw_kmb=name,
                       sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                       parent_sha256=original["sha256"], min_x=original["x_start"],
                       max_x=original["x_stop_inclusive"], q=candidate.num_qubits,
                       ops=len(candidate), compression=counts, original_paid=original["mean_paid"],
                       original_fine_rotations=original["precise_rotations"],
                       original_cost_in_scope=original["scope_width_times_C"], supplied_chart_phase_turns=str(off))
            records.append(row)
            print(json.dumps(row), flush=True)
    assert len(source_width) == 6 and len(records) == 6
    (out / "replays.json").write_text(json.dumps(records, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out)
