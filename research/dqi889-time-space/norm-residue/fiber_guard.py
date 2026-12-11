"""Certify a common norm class from the raw input, including zero prefixes."""

import argparse
from functools import cache
import json
from pathlib import Path

import forney as field
from norm_phase import CLASSES, FIBER, POINTS, PUBLIC, WIDTH, Planes, save, word
from totalize import conjunction, erase_conjunction


COUNTER = tuple(range(840, 847))
PERIOD_FLAGS = tuple(range(847, 852))
PERIOD = 852
VALID = 853
ZERO_WORK = tuple(range(854, 865))
CARRY = tuple(range(865, 871))
COMPARE_WORK = tuple(range(871, 875))
PERIOD_WORK = tuple(range(875, 878))


@cache
def multiply_gates(value):
    """In-place constant multiplication, synthesized from its binary matrix."""
    rows = field.rows_for([1 << j for j in range(12)], lambda x: field.mul(x, value), 12)
    elimination = []
    for j in range(12):
        pivot = next(i for i in range(j, 12) if rows[i] >> j & 1)
        if pivot != j:
            elimination.append((34, pivot, j))
            rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(12):
            if i != j and rows[i] >> j & 1:
                elimination.append((33, j, i))
                rows[i] ^= rows[j]
    assert rows == [1 << j for j in range(12)]
    return tuple(reversed(elimination))


@cache
def add_multiple_gates(value):
    return tuple((i, k) for i in range(12) for k in field.bits(field.mul(value, 1 << i)))


def rescale(gates, word_index, value):
    base = 12 * word_index
    gates.extend((t, base + a, base + b) for t, a, b in multiply_gates(value))


def add_multiple(gates, src, dest, value):
    gates.extend((33, 12 * src + i, 12 * dest + k) for i, k in add_multiple_gates(value))


@cache
def spectral_schedule(size):
    """Word-level operations for a negative-exponent Fourier transform."""
    assert size in (5, 13)
    matrix = [[POINTS[(-(4095 // size) * i * j) % 4095] for j in range(size)] for i in range(size)]
    reduction = []
    for j in range(size):
        pivot = next(i for i in range(j, size) if matrix[i][j])
        if pivot != j:
            reduction.append(("swap", j, pivot, 0))
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
        value = matrix[j][j]
        if value != 1:
            matrix[j] = [field.mul(x, field.powf(value, 4094)) for x in matrix[j]]
            reduction.append(("scale", j, j, value))
        for i in range(size):
            if i != j and (factor := matrix[i][j]):
                matrix[i] = [x ^ field.mul(y, factor) for x, y in zip(matrix[i], matrix[j])]
                reduction.append(("sum", j, i, factor))
    assert matrix == [[int(i == j) for j in range(size)] for i in range(size)]
    return list(reversed(reduction))


def transform(gates, indices):
    for operation, a, b, factor in spectral_schedule(len(indices)):
        aa, bb = indices[a], indices[b]
        if operation == "swap":
            gates.extend((34, u, v) for u, v in zip(word(aa), word(bb)))
        elif operation == "scale":
            rescale(gates, aa, factor)
        else:
            add_multiple(gates, aa, bb, factor)


def inverse_dft(ell):
    gates = []
    for j in range(FIBER):
        rescale(gates, j, POINTS[-ell * j % 4095])
    for offset in range(5):
        transform(gates, list(range(offset, FIBER, 5)))
    for offset in range(5):
        for index in range(13):
            rescale(gates, offset + 5 * index, POINTS[-CLASSES * offset * index % 4095])
    for index in range(13):
        transform(gates, list(range(5 * index, 5 * index + 5)))
    # Physical word t0+5*t1 holds e_x*x for x=g^(ell+63*(t1+13*t0)).
    for t0 in range(5):
        for t1 in range(13):
            point = ell + CLASSES * (t1 + 13 * t0)
            rescale(gates, t0 + 5 * t1, POINTS[-point % 4095])
    return gates


def xor_word_zero(c, index, target):
    data = word(index)
    for q in data:
        c.x(q)
    chain = conjunction(c, data, ZERO_WORK[:-1] + (target,))
    erase_conjunction(c, chain[:-1])
    for q in data:
        c.x(q)


def step_counter(c, index, subtract):
    """Controlled increment, using HMR with the complemented updated bit."""
    data = word(index)
    for q in data:
        c.x(q)
    zero_chain = conjunction(c, data, ZERO_WORK)
    present = ZERO_WORK[-1]
    c.x(present)
    for q in data:
        c.x(q)

    carry_in = (present,) + CARRY
    if subtract:
        for bit in COUNTER:
            c.x(bit)
    for a, bit, dest in zip(carry_in, COUNTER, CARRY):
        c.ccx(a, bit, dest)
    for a, bit in zip(carry_in, COUNTER):
        c.cx(a, bit)
    for a, bit, dest in reversed(list(zip(carry_in, COUNTER, CARRY))):
        c.x(bit)
        c.cz(a, bit, c.hmr(dest))
        c.x(bit)
    if subtract:
        for bit in COUNTER:
            c.x(bit)

    for q in data:
        c.x(q)
    c.x(present)
    erase_conjunction(c, zero_chain)
    for q in data:
        c.x(q)


def xor_admitted(c):
    # weight <= 35 iff bits 6,5 are both zero, or [6..2] is 01000.
    for controls, negative in (
        ((PERIOD, COUNTER[6], COUNTER[5]), (COUNTER[6], COUNTER[5])),
        ((PERIOD, *COUNTER[2:]), tuple(COUNTER[i] for i in (2, 3, 4, 6))),
    ):
        for q in negative:
            c.x(q)
        chain = conjunction(c, controls, COMPARE_WORK[:len(controls)-2] + (VALID,))
        erase_conjunction(c, chain[:-1])
        for q in negative:
            c.x(q)


def _apply_fiber(c, ell):
    lift = []
    for j in range(5):
        add_multiple(lift, j, j + 65, POINTS[65 * ell])
    for gate in lift:
        c.emit(*gate)
    for j, q in enumerate(PERIOD_FLAGS):
        xor_word_zero(c, 65 + j, q)
    period_chain = conjunction(c, PERIOD_FLAGS, PERIOD_WORK + (PERIOD,))

    dft = inverse_dft(ell)
    for gate in dft:
        c.emit(*gate)
    for index in range(FIBER):
        step_counter(c, index, False)
    xor_admitted(c)
    for t0 in range(5):
        for t1 in range(13):
            point = ell + CLASSES * (t1 + 13 * t0)
            addr = 12 * (t0 + 5 * t1)
            for bit in range(12):
                c.cz(VALID, addr + bit, 12 * point + bit)
    xor_admitted(c)
    for index in reversed(range(FIBER)):
        step_counter(c, index, True)
    for gate in reversed(dft):
        c.emit(*gate)

    erase_conjunction(c, period_chain)
    for j, q in reversed(list(enumerate(PERIOD_FLAGS))):
        xor_word_zero(c, 65 + j, q)
    for gate in reversed(lift):
        c.emit(*gate)


def build(output):
    planes = Planes()
    coins = PUBLIC
    for ell in range(CLASSES):
        c = field.Circuit()
        c.q, c.c = WIDTH, coins
        _apply_fiber(c, ell)
        for gate in c.g:
            planes.emit(*gate)
        coins = c.c
    planes.clear(PUBLIC, coins)
    result = save(planes, output, coins)
    result.update(scope="exact diagonal phase for one norm class, identity on other supports of weight <=35",
                  fibers=CLASSES, paid_per_fiber=result["paid"] // CLASSES)
    assert result["paid"] % CLASSES == 0
    output.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    build(parser.parse_args().output)
