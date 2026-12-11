"""Compile inversion-free Loewner interfaces using the measured field tensor."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "physical"))
import generate as g


LEFT, RIGHT = g.U, g.ROTATING
ETA, SLOPE = LEFT[:2]
COEFFICIENT, CONSTANT_ETA, VALUE, AUX = (840, 852, 864, 876)
SLOPE_ZERO, ETA_NONZERO, CONSTANT, ZERO = range(AUX, AUX + 4)
FIRST, SECOND = g.A[:2]
GAP = FIRST ^ SECOND


def x(tape, wire):
    tape.append(f"X q{wire}\n")


def linear_word(tape, start, scale):
    g.linear(tape, g.constant_rows(scale), range(start, start + g.BITS))


def square_scale(tape, source, target, scale):
    for j in range(g.BITS):
        image = g.mul(scale, g.power(1 << j, 2))
        for k in g.bit_ids(image):
            g.cx(tape, source + j, target + k)


def evaluations(tape, bank, nodes):
    rows = [row for y in nodes for row in g.form_rows(
        (i * g.BITS, g.power(y, g.N - 1 - i)) for i in range(g.N)
    )]
    g.linear(tape, rows, range(bank[0], bank[0] + g.N * g.BITS))


def whole_left_chart():
    """Store t_A (coefficients) and U(B) after absorbing X^35+alpha."""
    tape = []
    for u, w in zip(LEFT, RIGHT):
        g.add_constant_product(tape, u, w, g.BETA)
        for j in range(g.BITS):
            g.qswap(tape, u + j, w + j)
    evaluations(tape, RIGHT, g.B)
    return tape


def packed_prefix():
    """Store T(A) with its first two slots (eta,slope), and t_B+eta+y*slope."""
    tape = []
    for u, w in zip(LEFT, RIGHT):
        g.add_constant_product(tape, u, w, g.BETA)
        linear_word(tape, u, g.DELTA)
        g.add_constant_product(tape, w, u, 1)
        for j in range(g.BITS):
            g.qswap(tape, u + j, w + j)
    evaluations(tape, LEFT, g.A)
    evaluations(tape, RIGHT, g.B)
    g.add_constant_product(tape, ETA, SLOPE, 1)
    linear_word(tape, SLOPE, g.power(GAP, -1))
    g.add_constant_product(tape, SLOPE, ETA, FIRST)
    for y, r in zip(g.B, RIGHT):
        g.add_constant_product(tape, ETA, r, 1)
        g.add_constant_product(tape, SLOPE, r, y)
    return tape


def branch_flags():
    tape = []
    g.nonzero(tape, SLOPE, COEFFICIENT, SLOPE_ZERO)
    x(tape, SLOPE_ZERO)
    g.nonzero(tape, ETA, COEFFICIENT, ETA_NONZERO)
    g.ccx(tape, SLOPE_ZERO, ETA_NONZERO, CONSTANT)
    g.cx(tape, SLOPE_ZERO, ZERO)
    g.cx(tape, CONSTANT, ZERO)
    g.add_constant_product(tape, ETA, CONSTANT_ETA, 1, SLOPE_ZERO)
    return tape


def coefficient_at(point, modulus):
    """Construct H(y) such that the second packed coordinate is H(y)*r+k(y)."""
    tape = []
    g.add_constant_product(tape, ETA, COEFFICIENT, 1)
    g.add_constant_product(tape, CONSTANT_ETA, COEFFICIENT, 1)
    g.add_constant_product(tape, SLOPE, COEFFICIENT, point ^ GAP)
    for bit in g.bit_ids(modulus):
        g.cx(tape, CONSTANT, COEFFICIENT + bit)
    return tape


def linear_part(tape, target, modulus):
    square_scale(tape, SLOPE, target, modulus)
    g.add_constant_product(tape, CONSTANT_ETA, target, modulus)
    for bit in g.bit_ids(modulus):
        g.cx(tape, ZERO, target + bit)


def query(tape, index):
    y, r = g.B[index], RIGHT[index]
    modulus = g.mul(y ^ FIRST, y ^ SECOND)
    prepare = coefficient_at(y, modulus)
    tape.extend(prepare)
    g.product(tape, [(COEFFICIENT, 1)], [(r, 1)], [(VALUE, 1)])
    tape.extend(reversed(prepare))
    linear_part(tape, VALUE, modulus)


def exact_zero(tape, sources, flag):
    controls = [word + bit for word in sources for bit in range(g.BITS)]
    # Borrow measured-chart data outside the two consumed A slots. The
    # conjunction ladder returns them even if every borrowed bit is dirty.
    borrowed = list(range(g.BITS * 2, g.BITS * 2 + len(controls) - 2))
    g.toggle_if_zero(tape, controls, borrowed, 1 << flag)


def one_word_query(index, target, workspace=CONSTANT_ETA, flag=888):
    """XOR the second homogeneous coordinate using one *dirty* field word."""
    return one_word_query_at(g.B[index], RIGHT[index], target, workspace, flag)


def one_word_query_at(y, r, target, workspace, flag):
    """The same affine residual formula at any node distinct from the pair."""
    modulus = g.mul(y ^ FIRST, y ^ SECOND)
    zeros_slope, zeros_both = [], []
    exact_zero(zeros_slope, [SLOPE], flag)
    exact_zero(zeros_both, [SLOPE, ETA], flag)
    prepare = []
    g.add_constant_product(prepare, ETA, workspace, 1)
    g.add_constant_product(prepare, SLOPE, workspace, y ^ GAP)
    prepare.extend(zeros_slope)
    g.add_constant_product(prepare, ETA, workspace, 1, flag)
    for bit in g.bit_ids(modulus):
        g.cx(prepare, flag, workspace + bit)
    prepare.extend(reversed(zeros_slope))
    prepare.extend(zeros_both)
    for bit in g.bit_ids(modulus):
        g.cx(prepare, flag, workspace + bit)
    prepare.extend(reversed(zeros_both))

    product = []
    g.product(product, [(workspace, 1)], [(r, 1)], [(target, 1)])
    tape = product + prepare + product + prepare[::-1]
    square_scale(tape, SLOPE, target, modulus)
    tape.extend(zeros_slope)
    g.add_constant_product(tape, ETA, target, modulus, flag)
    tape.extend(reversed(zeros_slope))
    tape.extend(zeros_both)
    for bit in g.bit_ids(modulus):
        g.cx(tape, flag, target + bit)
    tape.extend(reversed(zeros_both))
    return tape


def first_right_pivot():
    """After two A nodes, consume B[0] and return the pair at B[1]."""
    u0, u1 = RIGHT[:2]
    v0, v1, flag = VALUE, AUX, 888
    coefficient, value = COEFFICIENT, CONSTANT_ETA
    prepare = one_word_query(0, v0) + one_word_query(1, v1)
    tape = prepare.copy()
    g.product(tape, [(u0, 1)], [(v1, 1)], [(coefficient, 1)])
    g.product(tape, [(v0, 1)], [(u1, 1)], [(coefficient, 1)])
    choose = []
    x(choose, flag)
    for sources in ([SLOPE], [v0], [SLOPE, u0], [SLOPE, v0]):
        exact_zero(choose, sources, flag)
    tape.extend(choose)
    delta = g.B[0] ^ g.B[1]
    g.add_constant_product(tape, u1, value, delta)
    g.add_constant_product(tape, u1, value, delta, flag)
    g.add_constant_product(tape, v1, value, delta, flag)
    x(tape, flag)
    for bit in range(g.BITS):
        g.qswap(tape, coefficient + bit, value + bit, flag)
    x(tape, flag)
    tape.extend(reversed(choose))
    tape.extend(reversed(prepare))
    # In the all-zero cell the packed pair had its rows reversed.
    orient = []
    exact_zero(orient, [SLOPE, ETA], flag)
    tape.extend(orient)
    for bit in range(g.BITS):
        g.qswap(tape, coefficient + bit, value + bit, flag)
    tape.extend(reversed(orient))
    return tape


def bilinear_phase(tape, left, b, public, temporary):
    rows = g.form_rows(left)
    for form, term in g.TENSOR:
        a, *rest_a = g.bit_ids(g.xors(rows[i] for i in g.bit_ids(form)))
        first, *rest_b = g.bit_ids(form)
        for bit in g.bit_ids(term):
            tape.append(f"BIT_INVERT b{temporary} if b{public + bit}\n")
        for wire in rest_a:
            g.cx(tape, wire, a)
        for bit in rest_b:
            g.cx(tape, b + bit, b + first)
        tape.append(f"CZ q{a} q{b + first} if b{temporary}\n")
        for bit in reversed(rest_b):
            g.cx(tape, b + bit, b + first)
        for wire in reversed(rest_a):
            g.cx(tape, wire, a)
        for bit in g.bit_ids(term):
            tape.append(f"BIT_INVERT b{temporary} if b{public + bit}\n")


def both_components_phase(packed, flags):
    tape = packed + flags
    for j, (y, r) in enumerate(zip(g.B, RIGHT)):
        modulus = g.mul(y ^ FIRST, y ^ SECOND)
        row = 2 * g.BITS * j
        tape.extend(g.phase(r, g.BITS, row))
        prepare = coefficient_at(y, modulus)
        tape.extend(prepare)
        bilinear_phase(tape, [(COEFFICIENT, 1)], r, row + g.BITS, g.WIDTH)
        tape.extend(reversed(prepare))
        linear = []
        linear_part(linear, VALUE, modulus)
        tape.extend(linear)
        tape.extend(g.phase(VALUE, g.BITS, row + g.BITS))
        tape.extend(reversed(linear))
    tape.extend(reversed(flags))
    tape.extend(reversed(packed))
    return tape


def transpose_linear_phase(tape, word, scale, public, temporary):
    for bit in range(g.BITS):
        controls = [f"BIT_INVERT b{temporary} if b{public + j}\n"
                    for j in g.bit_ids(g.mul(1 << bit, scale))]
        tape.extend(controls)
        tape.append(f"Z q{word + bit} if b{temporary}\n")
        tape.extend(reversed(controls))


def nonpivot_frontier_phase(packed):
    """Apply a mask to the nonpivot row after B[0], shared across all B[1:]."""
    t, flat, k, u_times_k, flag = COEFFICIENT, CONSTANT_ETA, VALUE, AUX, 888
    u0, y0 = RIGHT[0], g.B[0]
    m0 = g.mul(y0 ^ FIRST, y0 ^ SECOND)
    prepare = []
    square_scale(prepare, SLOPE, k, 1)
    zeros_slope, zeros_both = [], []
    exact_zero(zeros_slope, [SLOPE], flag)
    exact_zero(zeros_both, [SLOPE, ETA], flag)
    prepare.extend(zeros_slope)
    g.add_constant_product(prepare, ETA, k, 1, flag)
    g.add_constant_product(prepare, u0, flat, 1, flag)
    prepare.extend(reversed(zeros_slope))
    prepare.extend(zeros_both)
    g.cx(prepare, flag, k)
    g.add_constant_product(prepare, u0, flat, 1, flag)
    prepare.extend(reversed(zeros_both))
    g.product(prepare, [(SLOPE, 1)], [(u0, 1)], [(t, 1)])
    g.product(prepare, [(k, 1)], [(u0, 1)], [(u_times_k, 1)])

    tape = packed + prepare
    temporary = (g.N - 1) * g.BITS
    for j, (y, r) in enumerate(zip(g.B[1:], RIGHT[1:])):
        m = g.mul(y ^ FIRST, y ^ SECOND)
        public = j * g.BITS
        coefficient = [(t, y ^ y0), (flat, m ^ m0), (k, m0)]
        bilinear_phase(tape, coefficient, r, public, temporary)
        transpose_linear_phase(tape, u_times_k, m, public, temporary)
    tape.extend(reversed(prepare))
    tape.extend(reversed(packed))
    return tape


def final_scaling():
    """Divide the 35 homogeneous carriers by one supplied gauge, kept as input."""
    gauge, reciprocal, scratch1, scratch2, is_zero = (
        COEFFICIENT, CONSTANT_ETA, VALUE, AUX, 888,
    )
    tape = []
    not_zero = []
    g.nonzero(not_zero, gauge, scratch1, is_zero)
    x(not_zero, is_zero)
    tape.extend(not_zero)
    g.cx(tape, is_zero, gauge)
    inverse = []
    g.norm_inverse(inverse, gauge, reciprocal, scratch1, scratch2)
    tape.extend(inverse)
    for word in RIGHT:
        g.product(tape, [(reciprocal, 1)], [(word, 1)], [(scratch1, 1)])
        for j in range(g.BITS):
            g.qswap(tape, scratch1 + j, word + j)
        g.product(tape, [(gauge, 1)], [(word, 1)], [(scratch1, 1)])
    tape.extend(reversed(inverse))
    g.cx(tape, is_zero, gauge)
    tape.extend(reversed(not_zero))
    return tape


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    packed, flags = packed_prefix(), branch_flags()
    full_left = whole_left_chart()
    forward = packed + flags
    query(forward, 0)
    g.cx(forward, CONSTANT, 880)
    g.cx(forward, ZERO, 881)
    forward.extend(reversed(flags))
    continued = packed + first_right_pivot()
    scale = final_scaling()
    cases = {
        "whole_left_chart": (full_left, 840, 0),
        "packed_two_points": (packed, 840, 0),
        "query_first_right": (forward, 882, 0),
        "query_first_right_undo": (forward + forward[::-1], 882, 0),
        "consume_first_right": (continued, 889, 0),
        "consume_first_right_undo": (continued + continued[::-1], 889, 0),
        "packed_pair_mask": (both_components_phase(packed, flags), 880, 841),
        "nonpivot_frontier_mask": (nonpivot_frontier_phase(packed), 889, 409),
        "final_scale": (scale, 889, 0),
        "final_scale_undo": (scale + scale[::-1], 889, 0),
    }
    receipts = {key: g.emit(args.out / f"{key}.kmb", gates, nq, nb)
                for key, (gates, nq, nb) in cases.items()}
    (args.out / "build.json").write_text(json.dumps({"tapes": receipts}, indent=2) + "\n")
    for key, receipt in receipts.items():
        print(key, receipt["qubits"], receipt["paid"], receipt["sha256"], flush=True)


if __name__ == "__main__":
    main()
