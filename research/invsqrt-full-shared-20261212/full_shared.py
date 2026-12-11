"""A full-domain reversible InvSqrt spline with shared coefficient and phase circuits."""

import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

import kickmix as km
import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "invsqrt-parity-carry-20261212"))
from carry_phase import carry_into, dirty_mcx


MAX_X = 3_133_452
NORMAL_BITS = 22
RADIX_POWER = 10
RESIDUE_BITS = 11
BASE_FRACTION = 30
SLOPE_FRACTION = 37


def tables():
    """Build one pair of tables for the normalized interval [1, 4)."""
    low = np.arange(1 << 12, dtype=np.int64) << 10
    low = np.maximum(low, 1 << 20)  # fill unreachable addresses by extending the first row
    size = np.where(low < (1 << 21), 1024, 2048)
    left = low & -size
    a = left * 2.**-20
    h = size * 2.**-20
    first, last = a**-.5, (a + h)**-.5
    # The secant is above the convex curve. Move it down by half of a uniform
    # upper bound for its error, using f''(a) h^2 / 8 over the cell.
    bias = 3 * a**-2.5 * h**2 / 64
    slope = np.rint((first - last) / size * 2.**SLOPE_FRACTION).astype(np.int64)
    relative_origin = left & ((1 << RESIDUE_BITS) - 1)
    base = np.rint((first - bias + relative_origin * slope * 2.**-SLOPE_FRACTION)
                   * 2.**BASE_FRACTION).astype(np.int64)
    assert (base > 0).all() and (base < (1 << BASE_FRACTION)).all()
    assert (slope > 0).all()
    return list(map(int, base)), list(map(int, slope))


def check_model(base, slope):
    worst = (0., 0)
    margin = 1.
    for k in range(RADIX_POWER + 1):
        raw = np.arange(4**k, min(MAX_X + 1, 4**(k + 1)))
        m = raw << (2 * (RADIX_POWER - k))
        addr = m >> 10
        residue = m & ((1 << RESIDUE_BITS) - 1)
        approx = (np.take(base, addr) * 2.**-BASE_FRACTION
                  - np.take(slope, addr) * residue * 2.**-SLOPE_FRACTION) * 2.**-k
        ref = raw**-.5
        allowed = ref * 2.**-24
        err = np.abs(approx - ref)
        at = int(np.argmax(err / allowed))
        worst = max(worst, (float(err[at] / allowed[at]), int(raw[at])))
        margin = min(margin, float(np.min(allowed - err)))
    assert worst[0] < 1, worst
    return dict(inputs=MAX_X, worst_ratio=worst[0], worst_x=worst[1], margin_turns=margin)


class Tape:
    """An involutory scratch segment that can be appended in either order."""

    def __init__(self):
        self.ops = []

    def x(self, q):
        self.ops.append(("x", (q,)))

    def cx(self, control, q):
        self.ops.append(("cx", (control, q)))

    def ccx(self, first, second, q):
        self.ops.append(("ccx", (first, second, q)))

    def cswap(self, control, first, second):
        self.ops.append(("cswap", (control, first, second)))

    def append(self, builder, reverse=False):
        for op, args in reversed(self.ops) if reverse else self.ops:
            getattr(builder, op)(*args)


def normalize(x, shift, scratch):
    tape = Tape()
    for j in reversed(range(len(shift))):
        width = 2 << j
        upper = x[-width:]
        for q in upper:
            tape.x(q)
        if width > 2:
            dirty_mcx(tape, upper, shift[j], x[:-width] + scratch)
        else:
            tape.ccx(*upper, shift[j])
        for q in upper:
            tape.x(q)
        used = set()
        for i in range(len(x)):
            if i in used:
                continue
            used.add(i)
            nxt = (i + width) % len(x)
            while nxt != i:
                tape.cswap(shift[j], x[i], x[nxt])
                used.add(nxt)
                nxt = (nxt + width) % len(x)
    return tape


def xor_word(tape, target, value, flags, borrow):
    if not value:
        return
    bits = [q for i, q in enumerate(target) if value >> i & 1]
    if not flags:
        for q in bits:
            tape.x(q)
    elif len(flags) == 1:
        for q in bits:
            tape.cx(flags[0], q)
    else:
        lead, *tail = bits
        for q in tail:
            tape.cx(lead, q)
        if len(flags) == 2:
            tape.ccx(*flags, lead)
        else:
            dirty_mcx(tape, flags, lead, borrow)
        for q in tail:
            tape.cx(lead, q)


def lookup(address, target, work, rows, borrow, enabled=()):
    """Co-factor common rows, then use XOR differences for the last few bits."""
    tape = Tape()

    def bottom(low, flag, words):
        # Vector-valued Mobius transform over GF(2) in one small subtree.
        poly = list(words)
        for bit in range(len(low)):
            for j in range(len(poly)):
                if j >> bit & 1:
                    poly[j] ^= poly[j ^ (1 << bit)]
        for mask, word in enumerate(poly):
            if word:
                flags = flag + tuple(q for i, q in enumerate(reversed(low)) if mask >> i & 1)
                xor_word(tape, target, word, enabled + flags, borrow)

    def top(depth, flag, words):
        if not any(words):
            return
        if len(words) <= 2 or (flag and depth > len(work)):
            bottom(address[depth:], flag, words)
            return
        common = words[0]
        xor_word(tape, target, common, enabled + flag, borrow)
        if all(word == common for word in words):
            return
        bit = address[depth]
        mid = len(words) // 2
        for val, half in enumerate((words[:mid], words[mid:])):
            residual = [word ^ common for word in half]
            if not any(residual):
                continue
            if val == 0:
                tape.x(bit)
            if not flag:
                top(depth + 1, (bit,), residual)
            elif all(v == residual[0] for v in residual):
                xor_word(tape, target, residual[0], enabled + flag + (bit,), borrow)
            else:
                child = work[depth - 1]
                tape.ccx(flag[0], bit, child)
                top(depth + 1, (child,), residual)
                tape.ccx(flag[0], bit, child)
            if val == 0:
                tape.x(bit)

    top(0, (), rows)
    return tape


def lookup_guarded(address, target, work, rows, borrow, split):
    """Use address-prefix lines as clean scratch while their selector is true."""
    tape = Tape()
    prefix, suffix = address[:split], address[split:]
    enable, *aux = work
    stride = 1 << len(suffix)

    for index in range(1 << split):
        values = rows[index * stride:(index + 1) * stride]
        if not any(values):
            continue
        toggle = Tape()
        for j, q in enumerate(reversed(prefix)):
            if not index >> j & 1:
                toggle.x(q)
        if split == 2:
            toggle.ccx(*prefix, enable)
        else:
            dirty_mcx(toggle, prefix, enable, borrow + suffix)
        for q in prefix:
            toggle.x(q)
        local = lookup(suffix, target, prefix + aux, values, borrow, enabled=(enable,))
        tape.ops.extend(toggle.ops)
        tape.ops.extend(local.ops)
        tape.ops.extend(reversed(toggle.ops))
    return tape


def choose_lookup(address, target, work, rows, borrow, *, guarded):
    direct = lookup(address, target, work, rows, borrow)
    if not guarded or len(work) >= len(address) - 2:
        return direct
    options = [direct]
    for split in range(2, min(6, len(address))):
        options.append(lookup_guarded(address, target, work, rows, borrow, split))
    return min(options, key=lambda tape: sum(op == "ccx" for op, _ in tape.ops))


def lookup_batch(address, target, work, rows, cache, group_bits):
    """Fetch adjacent rows in borrowed storage and cancel the unknown offsets."""
    count = 1 << group_bits
    width = len(target)
    words = cache[:count * width]
    loans = cache[count * width:] + address[-group_bits:]
    packed = [sum(rows[j + i] << (width * i) for i in range(count))
              for j in range(0, len(rows), count)]
    table = lookup(address[:-group_bits], words, work, packed, loans)
    # Follow the low-to-high choice tree in a fixed loop over the banks.
    select = Tape()
    for j, control in enumerate(reversed(address[-group_bits:])):
        stride = (1 << j) * width
        for k in range(0, len(words), 2 * stride):
            for i in range(width):
                select.cswap(control, words[k + i], words[k + stride + i])
    copy = [("cx", (a, b)) for a, b in zip(words[:width], target, strict=True)]
    read = select.ops + copy + list(reversed(select.ops))
    tape = Tape()
    tape.ops = read + table.ops + read + list(reversed(table.ops))
    return tape


def move_word(shift, work, slots, width):
    """Shift a word into the part of the data padding known to be zero."""
    tape = Tape()

    def visit(depth, prefix, parent):
        if depth == len(shift):
            for j in reversed(range(width)):
                tape.cswap(parent, slots[j], slots[j + prefix])
            return
        bit = shift[-1 - depth]
        rest = len(shift) - depth - 1
        for b in (0, 1):
            child = 2 * prefix + b
            if (child << rest) > RADIX_POWER or ((child + 1) << rest) <= 1:
                continue
            if b == 0:
                tape.x(bit)
            if parent is None:
                visit(depth + 1, child, bit)
            else:
                active = work[depth - 1]
                tape.ccx(parent, bit, active)
                visit(depth + 1, child, active)
                tape.ccx(parent, bit, active)
            if b == 0:
                tape.x(bit)

    visit(0, 0, None)
    return tape


def move_word_binary(shift, slots, width):
    """At step d, at most d-1 earlier slots were added and 2d pads are clean."""
    tape = Tape()
    for j, control in enumerate(shift):
        step = 1 << j
        earlier = min(step - 1, RADIX_POWER - step)
        for src in reversed(range(width + earlier)):
            tape.cswap(control, slots[src], slots[src + step])
    return tape


class ScaledPhase:
    def __init__(self, cb, pad, shift, fast):
        self.cb = cb
        self.pad = pad
        self.shift = shift
        self.fast = fast
        self.corrections = defaultdict(Fraction)

    def word(self, word, work, angle):
        """Phase word * 2^shift, subtracting the phase of the unchanged dirty padding."""
        assert not (set(word) & set(self.pad))
        slots = list(word) + self.pad
        width = len(word)
        for i, q in enumerate(self.pad, width):
            value = -(angle * (1 << i))
            if self.fast:
                self.corrections[q] += value
            else:
                self.cb.z_pow(q, value)
        routing = (move_word_binary(self.shift, slots, width) if self.fast
                   else move_word(self.shift, work, slots, width))
        routing.append(self.cb)
        for i, q in enumerate(slots):
            self.cb.z_pow(q, angle * (1 << i))
        routing.append(self.cb, reverse=True)

    def finish(self):
        for q, value in self.corrections.items():
            if value:
                self.cb.z_pow(q, value)


def group_phase(cb, terms, scaler, work, angle):
    """Compress the equal-angle parities, then move their shared integer weight."""
    pending = list(terms)
    carry = work[0]
    while len(pending) >= 3:
        a, b, c = pending[-3:]
        carry_into(cb, a, b, c, carry)
        cb.cx(b, a)
        cb.cx(c, a)
        scaler.word([a, carry], work[1:], angle)
        cb.cx(c, a)
        cb.cx(b, a)
        carry_into(cb, a, b, c, carry)
        del pending[-3:]
    if len(pending) == 2:
        a, b = pending
        cb.ccx(a, b, carry)
        cb.cx(b, a)
        scaler.word([a, carry], work[1:], angle)
        cb.cx(b, a)
        cb.ccx(a, b, carry)
    elif pending:
        scaler.word(pending, work, angle)


def multiply_phase(cb, residual, limb, scaler, work, angle):
    diagonals = defaultdict(list)
    for i, a in enumerate(residual):
        for j, b in enumerate(limb):
            diagonals[i + j].append((a, b))
    for weight, edges in sorted(diagonals.items()):
        for a, b in edges:
            cb.cx(a, b)
        group_phase(cb, [b for _, b in edges], scaler, work, angle * (1 << weight))
        for a, b in reversed(edges):
            cb.cx(a, b)
    scale = (1 << len(residual)) - 1
    scaler.word(limb, work, -angle * scale)


def commission(cb, name, action):
    start = cb.finish_circuit()
    action()
    end = cb.finish_circuit()
    a, b = start.operation_statistics(), end.operation_statistics()
    return dict(section=name, operations=len(end) - len(start),
                paid=b.num_toffoli_like - a.num_toffoli_like,
                rotations=b.num_z_pow(min_clifford_hierarchy_level=4)
                - a.num_z_pow(min_clifford_hierarchy_level=4))


def build(base, slope, limb_size, fast, batch):
    cb = km.CircuitBuilder()
    cb.set_max_qubits(35)
    x = list(cb.create_quantum_register(NORMAL_BITS, "x"))
    shift = list(cb.alloc_qubits(4))
    scratch = list(cb.alloc_qubits(9))
    address = list(reversed(x[10:]))
    residual = x[:RESIDUE_BITS]
    scaler = ScaledPhase(cb, x[:RADIX_POWER], shift, fast)
    info = []

    normal = normalize(x, shift, scratch)
    info.append(commission(cb, "normalize", lambda: normal.append(cb)))
    slope_width = max(slope).bit_length()

    def values(rows, bits, prefix, emit_phase):
        for off in range(0, bits, limb_size):
            width = min(limb_size, bits - off)
            word, work = scratch[:width], scratch[width:]
            values = [(row >> off) & ((1 << width) - 1) for row in rows]
            if batch:
                group_bits = 2 if width <= 3 else 1
                tape = lookup_batch(address, word, work, values, x[:10] + shift, group_bits)
            else:
                tape = lookup(address, word, work, values, x[:10])
            info.append(commission(cb, f"{prefix}_{off}_lookup", lambda: tape.append(cb)))
            info.append(commission(cb, f"{prefix}_{off}_phase", lambda: emit_phase(off, word, work)))
            info.append(commission(cb, f"{prefix}_{off}_unlookup", lambda: tape.append(cb, reverse=True)))

    values(base, BASE_FRACTION, "base", lambda j, word, work: scaler.word(
        word, work, Fraction(2)**(1 + j - BASE_FRACTION - RADIX_POWER)))
    values(slope, slope_width, "slope", lambda j, word, work: multiply_phase(
        cb, residual, word, scaler, work, Fraction(2)**(j - SLOPE_FRACTION - RADIX_POWER)))

    def linear_residue():
        scale = (1 << slope_width) - 1
        for j in range(0, len(residual), limb_size):
            block = residual[j:j + limb_size]
            word, work = scratch[:len(block)], scratch[len(block):]
            for a, b in zip(block, word, strict=True):
                cb.cx(a, b)
            angle = -scale * Fraction(2)**(j - SLOPE_FRACTION - RADIX_POWER)
            scaler.word(word, work, angle)
            for a, b in zip(block, word, strict=True):
                cb.cx(a, b)

    info.append(commission(cb, "residue_phase", linear_residue))
    info.append(commission(cb, "padding_correction", scaler.finish))
    info.append(commission(cb, "unnormalize", lambda: normal.append(cb, reverse=True)))
    return cb.finish_circuit(), info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--limb-size", type=int, default=4, choices=(3, 4, 5))
    parser.add_argument("--direct-route", action="store_true")
    parser.add_argument("--batch", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    base, slope = tables()
    model = check_model(base, slope)
    circuit, info = build(base, slope, args.limb_size, not args.direct_route, args.batch)
    tape = args.out / "invsqrt.kmb"
    circuit.to_file(str(tape), "kmb")
    stats = circuit.operation_statistics()
    receipt = dict(sha256=hashlib.sha256(tape.read_bytes()).hexdigest(), q=circuit.num_qubits,
                   ops=len(circuit), paid=stats.num_toffoli_like,
                   fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                   hmr=dict(stats).get("HMR", 0), model=model, sections=info,
                   limb_size=args.limb_size, batched_lookup=args.batch, binary_route=not args.direct_route)
    (args.out / "build.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: v for k, v in receipt.items() if k != "sections"}), flush=True)


if __name__ == "__main__":
    main()
