#!/usr/bin/env python3
"""Emit and check the reversible Cartier phase at the 32-word boundary."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import struct

from streamed_cyclic_phase import (
    D, N, RANK42, Tape, bits, lagrange, lower, mul, power, tr,
)

WIDTH = 889
MASK_BITS = 12 * N
NUMERATOR = [420 + 12 * i for i in range(32)]
EVAL_A, EVAL_B = 840, 852
G3, G2, GWORK = 840, 852, 864
CONTROLS = (876, 877, 878)
MEASUREMENT = MASK_BITS


class PhaseTape(Tape):
    def gate(self, opcode, *args):
        super().gate(opcode, *args)
        if opcode & 64:
            self.a[8].append(args[(opcode & 48) >> 4])

    def write_kmb(self, path):
        registers = [
            (b"D", range(0x80000000, 0x80000000 + 420)),
            (b"U", range(0x80000000 + 420, 0x80000000 + 804)),
            (b"History", range(0x80000000 + 804, 0x80000000 + 840)),
            (b"M", range(MASK_BITS)),
        ]
        with Path(path).open("wb") as stream:
            stream.write(bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf"))
            stream.write(struct.pack(
                "<4I9Q", 2, WIDTH, MASK_BITS + 12, len(registers),
                len(self.ops), len(self.a[2]), len(self.a[5]), len(self.a[7]),
                len(self.a[8]), len(self.a[9]), 0, 0, 0,
            ))
            for name, ids in registers:
                payload = struct.pack("<2I", len(name), len(ids)) + name
                payload += struct.pack(f"<{len(ids)}I", *ids)
                stream.write(struct.pack("<2Q", 0, len(payload)))
                stream.write(payload)
            stream.write(struct.pack("<2Q", 1, len(self.ops)))
            stream.write(self.ops)
            for plane in range(2, 10):
                stream.write(struct.pack("<2Q", plane, 4 * len(self.a[plane])))
                stream.write(struct.pack(f"<{len(self.a[plane])}I", *self.a[plane]))
            stream.write(struct.pack("<2Q", 10, 0))
            stream.write(struct.pack("<3Q", 11, 8, 0))


@lru_cache(None)
def frobenius_mask(mask, exponent):
    return sum(
        ((mask & power(1 << i, exponent)).bit_count() & 1) << i
        for i in range(12)
    )


@lru_cache(None)
def trace_mask(coefficient):
    return sum(tr(mul(coefficient, 1 << i)) << i for i in range(12))


def parity_into(tape, controls, target):
    for wire in controls:
        tape.cx(wire, target)


@lru_cache(None)
def frobenius_ops(exponent):
    """CNOT decomposition of the in-place 12-bit Frobenius permutation."""
    rows = [frobenius_mask(1 << i, exponent) for i in range(12)]
    eliminate = []
    for i in range(12):
        pivot = next(j for j in range(i, 12) if (rows[j] >> i) & 1)
        if pivot != i:
            rows[pivot], rows[i] = rows[i], rows[pivot]
            eliminate.append((0x22, pivot, i))
        for j in range(12):
            if j != i and (rows[j] >> i) & 1:
                rows[j] ^= rows[i]
                eliminate.append((0x21, i, j))
    assert rows == [1 << i for i in range(12)]
    return eliminate[::-1]


def frobenius_in_place(tape, word, exponent):
    for opcode, a, b in frobenius_ops(exponent):
        tape.gate(opcode, word + a, word + b)


def add_truncated_product(tape, left, right, target):
    """Independent product shear computed at 2*length-1 public field nodes."""
    for node, row in enumerate(lagrange(len(left) + len(right) - 1)):
        for bank, scratch in ((left, EVAL_A), (right, EVAL_B)):
            for i, word in enumerate(bank):
                tape.linear(word, scratch, power(node, i))
        for a, b, out in RANK42:
            outputs = [
                bit for word, coefficient in zip(target, row)
                for bit in bits(word, mul(coefficient, out))
            ]
            tape.term(bits(EVAL_A, a), bits(EVAL_B, b), outputs)
        for bank, scratch in ((right, EVAL_B), (left, EVAL_A)):
            for i, word in enumerate(bank):
                tape.linear(word, scratch, power(node, i))


def odd_section(tape, undo=False):
    even = NUMERATOR[::2]
    odd = NUMERATOR[1::2]
    if undo:
        for q in odd:
            frobenius_in_place(tape, q, 2)
    else:
        lower(tape, D[::2], odd)
    add_truncated_product(tape, even, D[1:32:2], odd)
    if undo:
        lower(tape, D[::2], odd, reverse=True)
    else:
        for q in odd:
            frobenius_in_place(tape, q, 2048)
    return odd


def reciprocal_word(tape, j, out, inputs, erase=False):
    """Generate g_j from G=D*G^2, or erase with phase-corrected HMR."""
    for i in range(12):
        tape.gate(0x50 if erase else 0x21,
                  out + i if erase else D[j] + i,
                  MEASUREMENT + i if erase else out + i)
        if erase:
            tape.gate(0x90, D[j] + i, MEASUREMENT + i)
    for k in range(1, (j + 1) // 2):
        left = D[j - 2*k]
        right = inputs[k]
        for left_mask, right_mask, product in RANK42:
            left_bits = bits(left, left_mask)
            right_bits = bits(right, frobenius_mask(right_mask, 2))
            if not erase and left != right:
                tape.term(left_bits, right_bits, bits(out, product))
                continue
            a, b, _ = CONTROLS
            parity_into(tape, left_bits, a)
            parity_into(tape, right_bits, b)
            if erase:
                for bit in bits(MEASUREMENT, product):
                    tape.gate(0xA0, a, b, bit)
            else:
                tape.term([a], [b], bits(out, product))
            parity_into(tape, right_bits, b)
            parity_into(tape, left_bits, a)
    if j % 2 == 0:
        source = inputs[j // 2]
        if not erase:
            tape.square_xor(source, out)
        else:
            for i in range(12):
                for bit in bits(MEASUREMENT, power(1 << i, 2)):
                    tape.gate(0x90, source + i, bit)
    if erase:
        for i in range(12):
            tape.gate(0x40, MEASUREMENT + i)


def add_phase_row(tape, state, j, word=None):
    """Apply Tr(g_j^2 * (UD)_{15-2j}) using Z/CZ or trace-weighted CCZ."""
    n = 15 - 2*j
    if j == 0:
        for target in bits(state[n], trace_mask(1)):
            tape.gate(0x10, target)
        for i in range(1, n + 1):
            for k in range(12):
                for target in bits(state[n-i], trace_mask(1 << k)):
                    tape.gate(0x20, D[i] + k, target)
        return
    for k in range(12):
        for target in bits(state[n], trace_mask(power(1 << k, 2))):
            tape.gate(0x20, word + k, target)
    for i in range(1, n + 1):
        for left, right, out in RANK42:
            forms = (bits(D[i], left), bits(word, frobenius_mask(right, 2)),
                     bits(state[n-i], trace_mask(out)))
            for wires, target in zip(forms, CONTROLS):
                parity_into(tape, wires, target)
            tape.gate(0x30, *CONTROLS)
            for wires, target in zip(forms, CONTROLS):
                parity_into(tape, wires, target)


def build_tail():
    tape = PhaseTape()
    state = odd_section(tape)
    add_phase_row(tape, state, 0)
    add_phase_row(tape, state, 1, D[1])
    tape.linear(D[2], G2)
    tape.square_xor(D[1], G2)
    add_phase_row(tape, state, 2, G2)
    inputs = [None, D[1], G2, G3]
    reciprocal_word(tape, 3, G3, inputs)
    add_phase_row(tape, state, 3, G3)
    for j in range(4, 8):
        reciprocal_word(tape, j, GWORK, inputs)
        add_phase_row(tape, state, j, GWORK)
        reciprocal_word(tape, j, GWORK, inputs, erase=True)
    reciprocal_word(tape, 3, G3, inputs, erase=True)
    tape.square_xor(D[1], G2)
    tape.linear(D[2], G2)
    odd_section(tape, undo=True)
    # Preserve the 889-wire integration layout in the standalone file.
    tape.gate(0x11, WIDTH-1)
    tape.gate(0x11, WIDTH-1)
    return tape


def verify_every_outcome(tape, shots):
    """Bit-pack basis inputs. Track a separate phase coefficient per HMR event."""
    packed = [
        sum(((row[i // 12] >> (i % 12)) & 1) << k for k, row in enumerate(shots))
        for i in range(840)
    ] + [0] * (WIDTH-840)
    qubits = packed[:]
    planes = [iter(plane) for plane in tape.a]
    classical = {}
    residual = []
    phase = 0
    all_shots = (1 << len(shots)) - 1
    for opcode in tape.ops:
        arity = (opcode & 48) >> 4
        targets = [next(planes[i]) for i in ((), (7,), (5, 6), (2, 3, 4))[arity]]
        called_bit = next(planes[9]) if opcode & 128 else None
        bit = next(planes[8]) if opcode & 64 else None
        if opcode == 0x50:
            classical[bit] = len(residual)
            residual.append(qubits[targets[0]])
            qubits[targets[0]] = 0
        elif opcode == 0x40:
            del classical[bit]
        elif opcode in (0x10, 0x20, 0x30, 0x90, 0xA0):
            term = all_shots
            for q in targets:
                term &= qubits[q]
            if called_bit is None:
                phase ^= term
            else:
                residual[classical[called_bit]] ^= term
        elif opcode == 0x11:
            qubits[targets[0]] ^= all_shots
        elif opcode == 0x21:
            qubits[targets[1]] ^= qubits[targets[0]]
        elif opcode == 0x22:
            a, b = targets
            qubits[a], qubits[b] = qubits[b], qubits[a]
        elif opcode == 0x31:
            a, b, c = targets
            qubits[c] ^= qubits[a] & qubits[b]
        else:
            raise ValueError(f"Unexpected opcode {opcode:#x}")
    assert qubits == packed and not classical
    assert all(coefficient == 0 for coefficient in residual)
    return [(phase >> k) & 1 for k in range(len(shots))], len(residual)


def native_check(tape, shots, phases, public_mask_words, directory):
    """Serialize, reload and run the actual local KMB via stock KickMix."""
    import kickmix as km
    import numpy as np
    import sys
    from importlib.metadata import version

    def to_bits(rows):
        a = np.array(rows, dtype=np.int64)
        return ((a[:, :, None] >> np.arange(12)) & 1).transpose(1, 2, 0).reshape(
            -1, len(rows)
        ).astype(bool)

    path = Path(directory) / "cartier-tail.kmb"
    tape.write_kmb(path)
    circuit = km.Circuit.from_file(path, format="kmb")
    stats = circuit.operation_statistics()
    want = np.array(phases, dtype=bool)
    targets = km.array([km.q(i) for i in range(840)])
    scratch = km.array([km.q(i) for i in range(840, WIDTH)])
    mask = km.array([km.b(i) for i in range(MASK_BITS)])
    measurements = km.array([km.b(MEASUREMENT + i) for i in range(12)])
    q0 = to_bits(shots)
    m0 = to_bits(public_mask_words)
    native = []
    for seed in (129773, 232836):
        sim = km.Simulator(batch_size=len(shots), seed=seed, counting_operations=True)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(targets, q0)
        sim.write_across_shots(mask, m0)
        sim.do(circuit)
        errs = {
            "phase": int((sim.read_phase_flipped_across_shots() ^ want).sum()),
            "data_and_history": int((sim.read_across_shots(targets) ^ q0).any(axis=0).sum()),
            "scratch": int(sim.read_across_shots(scratch).any(axis=0).sum()),
            "public_mask": int((sim.read_across_shots(mask) ^ m0).any(axis=0).sum()),
            "private_classical_bits": int(sim.read_across_shots(measurements).any(axis=0).sum()),
        }
        paid = int(sim.operation_statistics().num_toffoli_like)
        assert not any(errs.values()) and paid == 9156 * len(shots), (errs, paid)
        native.append(dict(seed=seed, errors=errs, total_paid=paid))
    counts = Counter(tape.ops)
    assert circuit.num_qubits == WIDTH and stats.num_toffoli_like == 9156
    return {
        "kmb_sha256": sha256(path.read_bytes()).hexdigest(),
        "kmb_bytes": path.stat().st_size,
        "declared_qubits": int(circuit.num_qubits),
        "data_and_history_qubits": 840,
        "max_nontrivial_scratch_qubits": 39,
        "total_ops": len(tape.ops),
        "counts": {f"{op:#04x}": n for op, n in sorted(counts.items())},
        "paid_per_shot": int(stats.num_toffoli_like),
        "cases_per_seed": len(shots),
        "runs": native,
        "engine": {
            "kickmix": version("kickmix"), "numpy": np.__version__,
            "python": sys.version.split()[0], "sha256": sha256(Path(km.__file__).read_bytes()).hexdigest(),
        },
    }
