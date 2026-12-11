"""Shared-norm DQI phase from 70 moments and the complete public mask."""

import argparse
from array import array
from collections import Counter
from functools import cache
import hashlib
import json
from pathlib import Path
import struct
import sys

import forney as field
import packed_return
import solve
from totalize import conjunction, erase_conjunction


WIDTH = 889
MOMENTS = 70
FIBER = 65
CLASSES = 63
PUBLIC = 4095 * 12
MASK_BASE = PUBLIC
INPUT_TEMP = MASK_BASE + CLASSES * FIBER * 12
FFT_TEMP = INPUT_TEMP + FIBER * 12
COINS = FFT_TEMP + FIBER * 12
NORM = tuple(range(873, 879))
ZERO_FLAGS = tuple(range(879, 884))
CHOSEN = 884
PARITY = 885
POINTS = [1]
for _ in range(4094):
    POINTS.append(field.mul(POINTS[-1], 2))
assert len(set(POINTS)) == 4095 and field.mul(POINTS[-1], 2) == 1


def word(index):
    return tuple(range(12 * index, 12 * (index + 1)))


def trace(value):
    return field.xor(field.powf(value, 1 << j) for j in range(12))


TRACE_ROW = sum(trace(1 << bit) << bit for bit in range(12))
MASK_OF = [sum(((TRACE_ROW & field.mul(value, 1 << bit)).bit_count() & 1) << bit for bit in range(12))
           for value in range(4096)]
DUAL = {mask: value for value, mask in enumerate(MASK_OF)}
assert len(DUAL) == 4096


class Planes:
    def __init__(self):
        self.op = bytearray()
        self.arg = [array("I") for _ in range(8)]

    def emit(self, t, a=-1, b=-1, z=-1, m=0, k=0):
        self.op.append(t)
        arity = (t & 48) >> 4
        if arity == 3:
            self.arg[0].append(a)
            self.arg[1].append(b)
            self.arg[2].append(z)
        elif arity == 2:
            self.arg[3].append(a)
            self.arg[4].append(b)
        elif arity == 1:
            self.arg[5].append(a)
        if t & 64:
            self.arg[6].append(m)
        if t & 128:
            self.arg[7].append(k)

    @cache
    def positions(self, scale, source_dual, target_dual):
        # At the public boundary and phase boundary the 12-bit words are
        # masks for the polynomial-basis coordinates, not field values.
        pairs = []
        for j in range(12):
            value = DUAL[1 << j] if source_dual else 1 << j
            value = field.mul(scale, value)
            column = MASK_OF[value] if target_dual else value
            pairs.extend((out, j) for out in field.bits(column))
        return tuple(pairs)

    def classical_add(self, src, dest, scale, *, source_dual=False, target_dual=False):
        pairs = self.positions(scale, source_dual, target_dual)
        self.op.extend(b"\xc2" * len(pairs))
        self.arg[6].extend(dest + i for i, _ in pairs)
        self.arg[7].extend(src + j for _, j in pairs)

    def clear(self, start, end):
        self.op.extend(b"\x40" * (end - start))
        self.arg[6].extend(range(start, end))


def public_dft(planes):
    """Compute 63 independent 65-point inverse Fourier transforms in GF(4096)."""
    for ell in range(CLASSES):
        # x_t = g^(ell+63t), and x_t^65 = g^(65ell). Absorb x_t^-1
        # into each public mask because S_j already includes one power of x_t.
        for t in range(FIBER):
            point = ell + CLASSES * t
            planes.classical_add(12 * point, INPUT_TEMP + 12 * t, POINTS[-point % 4095],
                                 source_dual=True)
        # t = t0+5*t1, j = j1+13*j0. The omitted cross term is 65*t1*j0.
        for t0 in range(5):
            for j1 in range(13):
                dst = FFT_TEMP + 12 * (13 * t0 + j1)
                for t1 in range(13):
                    t = t0 + 5 * t1
                    factor = POINTS[-(CLASSES * 5 * t1 * j1) % 4095]
                    planes.classical_add(INPUT_TEMP + 12 * t, dst, factor)
        for j in range(FIBER):
            dst = MASK_BASE + 12 * (FIBER * ell + j)
            for t0 in range(5):
                factor = POINTS[-(CLASSES * t0 + ell) * j % 4095]
                planes.classical_add(FFT_TEMP + 12 * (13 * t0 + j % 13), dst, factor,
                                     target_dual=True)
        planes.clear(INPUT_TEMP, COINS)


def xor_zero(c, controls, predicate):
    for q in controls:
        c.x(q)
    chain = conjunction(c, controls, tuple(range(852, 862)) + (predicate,))
    erase_conjunction(c, chain[:-1])
    for q in controls:
        c.x(q)


def xor_choice(c, index):
    c.x(ZERO_FLAGS[index])
    if index:
        chain = conjunction(c, ZERO_FLAGS[:index+1], tuple(range(852, 851 + index)) + (CHOSEN,))
        erase_conjunction(c, chain[:-1])
    else:
        c.cx(ZERO_FLAGS[0], CHOSEN)
    c.x(ZERO_FLAGS[index])


def xor_norm(c):
    # q840..851 holds the inverse. q852..872 is released after each inverse,
    # and q852..863 holds the product while the six output bits are updated.
    inverse = list(range(840, 852))
    scratch = list(range(852, 873))
    quotient = list(range(852, 864))
    rows = field.rows_for([1 << i for i in range(12)], lambda x: field.C12[x] & 63, 6)
    for j, flag in enumerate(ZERO_FLAGS):
        xor_zero(c, word(j), flag)
    for j in range(5):
        xor_choice(c, j)
        denominator = list(word(j))
        solve.inv_emit(c, denominator, inverse, scratch)
        tape = packed_return.Tape()
        tape.madd(tuple(inverse), word(j + 65), tuple(quotient))
        for segment in (tape.ops, reversed(tape.ops)):
            for gate in segment:
                if gate[0] == 0:
                    c.cx(*gate[1:])
                else:
                    assert gate[0] == 1
                    c.ccx(*gate[1:])
            if segment is tape.ops:
                for row, result in zip(rows, NORM):
                    wires = [quotient[k] for k in field.bits(row)]
                    for wire in wires:
                        c.cx(wire, PARITY)
                    c.ccx(CHOSEN, PARITY, result)
                    for wire in wires:
                        c.cx(wire, PARITY)
        solve.inv_emit(c, denominator, inverse, scratch)
        xor_choice(c, j)
    for j in reversed(range(5)):
        xor_zero(c, word(j), ZERO_FLAGS[j])


def apply_fiber_phase(c):
    ell_of = {field.C64[POINTS[65 * ell]]: ell for ell in range(CLASSES)}

    def visit(depth, prefix, parent):
        if depth == 6:
            if prefix:
                start = MASK_BASE + 12 * FIBER * ell_of[prefix]
                for q in range(FIBER * 12):
                    c.cz(parent, q, start + q)
            return
        target = 840 + depth
        control = NORM[depth]
        c.ccx(parent, control, target)
        visit(depth + 1, prefix | (1 << depth), target)
        c.cx(parent, target)
        visit(depth + 1, prefix, target)
        c.cx(parent, target)
        c.cz(parent, control, c.hmr(target))

    visit(1, 1, NORM[0])
    c.x(NORM[0])
    visit(1, 0, NORM[0])
    c.x(NORM[0])


def save(planes, path, bits):
    assert sys.byteorder == "little" and array("I").itemsize == 4
    count = Counter(planes.op)
    paid = count[49] + count[48]
    qubits = 1 + max(max(section, default=-1) for section in planes.arg[:6])
    assert qubits <= WIDTH
    with path.open("wb") as stream:
        stream.write(bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf"))
        stream.write(struct.pack("<4I", 2, qubits, bits, MOMENTS + 4095))
        stream.write(struct.pack("<9Q", len(planes.op), paid, len(planes.arg[3]),
                                 len(planes.arg[5]), len(planes.arg[6]), len(planes.arg[7]), 0, 0, 0))
        for prefix, count_words, quantum in (("S", MOMENTS, True), ("E", 4095, False)):
            for j in range(count_words):
                name = f"{prefix}{j}".encode()
                payload = struct.pack("<II", len(name), 12) + name + struct.pack(
                    "<12I", *(q | (0x80000000 if quantum else 0) for q in word(j))
                )
                stream.write(struct.pack("<QQ", 0, len(payload)))
                stream.write(payload)
        stream.write(struct.pack("<QQ", 1, len(planes.op)))
        stream.write(planes.op)
        for tag, section in enumerate(planes.arg, start=2):
            stream.write(struct.pack("<QQ", tag, 4 * len(section)))
            section.tofile(stream)
        stream.write(struct.pack("<QQQQQ", 10, 0, 11, 8, 0))
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return dict(qubits=qubits, c_bits=bits, ops=len(planes.op), paid=paid,
                sha256=digest, classical_xor=count[194], hmr=count[80])


def build(output):
    planes = Planes()
    public_dft(planes)
    c = field.Circuit()
    c.q, c.c = WIDTH, COINS
    xor_norm(c)
    first = len(c.g)
    apply_fiber_phase(c)
    phase_end = len(c.g)
    xor_norm(c)
    for gate in c.g:
        planes.emit(*gate)
    planes.clear(PUBLIC, c.c)
    result = save(planes, output, c.c)
    result.update(extract_paid=sum(g[0] == 49 for g in c.g[:first]),
                  select_and_phase_paid=sum(g[0] == 49 for g in c.g[first:phase_end]),
                  unextract_paid=sum(g[0] == 49 for g in c.g[phase_end:]),
                  scope="one norm class and a nonzero moment among S0..S4, or weight zero")
    output.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    build(parser.parse_args().output)
