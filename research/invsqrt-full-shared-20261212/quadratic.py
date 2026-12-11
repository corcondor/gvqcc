"""Full-domain quadratic spline reusing the normalized coefficient and phase kernels."""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import kickmix as km
import numpy as np

from full_shared import (
    BASE_FRACTION, MAX_X, NORMAL_BITS, RADIX_POWER, ScaledPhase,
    choose_lookup, commission, multiply_phase, normalize,
)


SQUARE_DROP = 15
DEFAULT_PRECISION = (BASE_FRACTION, 40, 12)


def spline(t, r, precision):
    fb, fl, fq = precision
    centers = ((np.maximum(np.arange(1 << (NORMAL_BITS - r)), 1 << (20 - r)) + .5)
               * 2.**(r - 20))
    h = 2.**(r - 1 - 20)
    # Absorb 3/4 h^2 times the cubic coefficient into the linear term. The
    # omitted cubic is then proportional to T_3((m - center)/h).
    slope = .5 * centers**-1.5 + .3125 * centers**-3.5 * (.75 * h*h)
    linear = np.rint(slope * 2.**(fl - 20)).astype(np.int64)
    base = np.rint((centers**-.5 + linear * 2.**(r - 1 - fl)) * 2.**fb).astype(np.int64)
    quad = np.rint(.375 * centers**-2.5 * 2.**fq).astype(np.int64)
    mid = ((2 * np.arange(1 << (t - 1)) + 1) << (r - t - 1)) - (1 << (r - 1))
    square = (mid**2 + (1 << (SQUARE_DROP - 1))) >> SQUARE_DROP
    return tuple(list(map(int, ar)) for ar in (base, linear, quad, square))


def check_model(t, r, precision, tables):
    fb, fl, fq = precision
    base, linear, quad, square = tables
    worst = (0., 0)
    margin = 1.
    failures = 0
    for k in range(RADIX_POWER + 1):
        x = np.arange(4**k, min(MAX_X + 1, 4**(k + 1)))
        m = x << (2 * (RADIX_POWER - k))
        j, d = m >> r, m & ((1 << r) - 1)
        index = d >> (r - t)
        q = np.take(square, np.minimum(index, (1 << t) - 1 - index))
        phase = np.take(base, j) * 2.**-fb
        phase -= np.take(linear, j) * d * 2.**-fl
        phase += np.take(quad, j) * q * 2.**(SQUARE_DROP - 40 - fq)
        phase *= 2.**-k
        exact = x**-.5
        tol = exact * 2.**-24
        err = abs(phase - exact)
        ix = int(np.argmax(err / tol))
        worst = max(worst, (float(err[ix] / tol[ix]), int(x[ix])))
        margin = min(margin, float(np.min(tol - err)))
        failures += int(np.count_nonzero(err > tol))
    return dict(inputs=MAX_X, worst_ratio=worst[0], worst_x=worst[1],
                margin_turns=margin, model_errors=failures)


def limbs(rows, width):
    for off in range(0, max(rows).bit_length(), width):
        length = min(width, max(rows).bit_length() - off)
        yield off, length, [(row >> off) & ((1 << length) - 1) for row in rows]


def build(t, r, precision, tables, width, square_width, quad_width, guarded):
    fb, fl, fq = precision
    base, linear, quad, square = tables
    cb = km.CircuitBuilder()
    cb.set_max_qubits(35)
    x = list(cb.create_quantum_register(NORMAL_BITS, "x"))
    shift = list(cb.alloc_qubits(4))
    scratch = list(cb.alloc_qubits(9))
    info = []
    address = list(reversed(x[r:]))
    residual = x[:r]
    scaler = ScaledPhase(cb, x[:RADIX_POWER], shift, True)
    normal = normalize(x, shift, scratch)
    info.append(commission(cb, "normalization", lambda: normal.append(cb)))

    def coefficient(rows, a, word, work, loan, name, action):
        tape = choose_lookup(a, word, work, rows, loan, guarded=guarded)
        info.append(commission(cb, name + "_load", lambda: tape.append(cb)))
        info.append(commission(cb, name + "_phase", action))
        info.append(commission(cb, name + "_unload", lambda: tape.append(cb, reverse=True)))

    for off, size, rows in limbs(base, width):
        word, work = scratch[:size], scratch[size:]
        angle = Fraction(2)**(1 + off - fb - RADIX_POWER)
        coefficient(rows, address, word, work, residual, f"base_{off}",
                    lambda: scaler.word(word, work, angle))

    for off, size, rows in limbs(linear, width):
        word, work = scratch[:size], scratch[size:]
        angle = Fraction(2)**(off - fl - RADIX_POWER)
        coefficient(rows, address, word, work, residual, f"linear_{off}",
                    lambda: multiply_phase(cb, residual, word, scaler, work, angle))

    def finish_linear():
        mask = (1 << max(linear).bit_length()) - 1
        for off in range(0, r, width):
            block = residual[off:off + width]
            word, work = scratch[:len(block)], scratch[len(block):]
            for a, b in zip(block, word, strict=True):
                cb.cx(a, b)
            scaler.word(word, work, -mask * Fraction(2)**(off - fl - RADIX_POWER))
            for a, b in zip(block, word, strict=True):
                cb.cx(a, b)

    info.append(commission(cb, "linear_residue_phase", finish_linear))
    square_address = list(reversed(x[r-t:r-1]))

    def square_block(tape, inverse=False):
        for a in square_address:
            cb.cx(x[r-1], a)
        tape.append(cb, inverse)
        for a in square_address:
            cb.cx(x[r-1], a)

    for off, size, rows in limbs(square, square_width):
        q, free = scratch[:size], scratch[size:]
        tape = choose_lookup(square_address, q, free, rows, address + x[:r-t], guarded=guarded)
        info.append(commission(cb, f"square_{off}_load", lambda: square_block(tape)))
        step = Fraction(2)**(off + SQUARE_DROP - 40 - fq - RADIX_POWER)
        for j, n, chunk in limbs(quad, quad_width):
            word, work = free[:n], free[n:]
            coefficient(chunk, address, word, work, residual, f"quadratic_{off}_{j}",
                        lambda: multiply_phase(cb, q, word, scaler, work, -step * (1 << j)))
        mask = (1 << max(quad).bit_length()) - 1
        info.append(commission(cb, f"quadratic_{off}_residue_phase",
                               lambda: scaler.word(q, free, mask * step)))
        info.append(commission(cb, f"square_{off}_unload", lambda: square_block(tape, True)))

    info.append(commission(cb, "padding_correction", scaler.finish))
    info.append(commission(cb, "unnormalization", lambda: normal.append(cb, True)))
    return cb.finish_circuit(), info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--square-address", type=int, default=8, choices=(8, 9, 10, 11, 12))
    parser.add_argument("--residue-bits", type=int, default=13, choices=(13, 14))
    parser.add_argument("--precision", type=int, nargs=3, default=DEFAULT_PRECISION, metavar=("BASE", "LINEAR", "QUADRATIC"))
    parser.add_argument("--base-width", type=int, default=4, choices=(3, 4, 5))
    parser.add_argument("--square-width", type=int, default=3, choices=(2, 3, 4, 5))
    parser.add_argument("--quad-width", type=int, default=2, choices=(1, 2, 3))
    parser.add_argument("--guarded", action="store_true")
    a = parser.parse_args()
    rows = spline(a.square_address, a.residue_bits, a.precision)
    model = check_model(a.square_address, a.residue_bits, a.precision, rows)
    print(json.dumps(model), flush=True)
    assert model["model_errors"] == 0
    c, sections = build(a.square_address, a.residue_bits, a.precision, rows,
                        a.base_width, a.square_width, a.quad_width, a.guarded)
    a.out.mkdir(parents=True, exist_ok=True)
    path = a.out / "invsqrt.kmb"
    c.to_file(str(path), "kmb")
    stats = c.operation_statistics()
    receipt = dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(), q=c.num_qubits,
                   ops=len(c), paid=stats.num_toffoli_like, hmr=dict(stats).get("HMR", 0),
                   fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                   model=model, sections=sections, square_address=a.square_address,
                   residue_bits=a.residue_bits, precision=list(a.precision),
                   base_width=a.base_width, square_width=a.square_width, quad_width=a.quad_width,
                   guarded_lookup=a.guarded)
    (a.out / "build.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: v for k, v in receipt.items() if k != "sections"}), flush=True)


if __name__ == "__main__":
    main()
