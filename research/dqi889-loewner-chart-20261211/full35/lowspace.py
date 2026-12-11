"""An in-place GF(4096) reciprocal with twelve work wires and one flag."""
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "physical"))
import generate as g


BITS, WIDTH = 12, 889
WORK, CONTROL, FLAG = 875, 887, 888
SUB_BASIS, SUB_INDEX = g.subfield_codec()
SUB = tuple(g.xors(SUB_BASIS[j] for j in g.bit_ids(i)) for i in range(64))
ONE = SUB_INDEX[1]
OMEGA = next(x for x in range(1, 4096) if g.power(x, 64) ^ x == 1)
DELTA = g.mul(OMEGA, OMEGA ^ 1)
WIRE_CODEC = {a ^ g.mul(OMEGA, b): i | (j << 6) for i, a in enumerate(SUB) for j, b in enumerate(SUB)}
assert len(WIRE_CODEC) == 4096
CODEC_ROWS = tuple(sum(((WIRE_CODEC[1 << i] >> j) & 1) << i for i in range(12)) for j in range(12))


def x(tape, wire):
    tape.append(f"X q{wire}\n")


def zero(tape, ctrl_zero, ctrl_one, target):
    """Toggle on mixed controls, restoring the arbitrary-content A wires."""
    for bit in ctrl_one:
        x(tape, bit)
    sources = list(ctrl_zero) + list(ctrl_one)
    if not sources:
        x(tape, target)
    elif len(sources) == 1:
        x(tape, sources[0])
        g.cx(tape, sources[0], target)
        x(tape, sources[0])
    elif len(sources) == 2:
        for bit in sources:
            x(tape, bit)
        g.ccx(tape, *sources, target)
        for bit in sources:
            x(tape, bit)
    else:
        g.toggle_if_zero(tape, sources, list(range(96, 96 + len(sources) - 2)), 1 << target)
    for bit in ctrl_one:
        x(tape, bit)


def toggle_terms(tape, controls, mask):
    if not controls:
        for q in g.bit_ids(mask):
            x(tape, q)
    elif len(controls) == 1:
        for q in g.bit_ids(mask):
            g.cx(tape, controls[0], q)
    elif len(controls) == 2:
        g.spread_product(tape, *controls, mask)
    else:
        for q in controls:
            x(tape, q)
        g.toggle_if_zero(tape, controls, list(range(96, 96 + len(controls) - 2)), mask)
        for q in controls:
            x(tape, q)


@cache
def inverse_coefficients(of_norm):
    inputs = (g.power(x, 2) ^ x ^ DELTA for x in SUB) if of_norm else SUB
    terms = [SUB_INDEX[g.power(x, 62)] for x in inputs]
    for j in range(6):
        for i in range(64):
            if i & (1 << j):
                terms[i] ^= terms[i ^ (1 << j)]
    return tuple((i, mask) for i, mask in enumerate(terms) if mask)


def inverse6_xor(tape, source, result, of_norm=False):
    # The second work half is clean for every use. Share the four nonlinear
    # monomials on the first three input bits, and emit each high monomial once.
    groups = dict(inverse_coefficients(of_norm))
    low_words = {1 << j: source + j for j in range(3)}
    prep = []
    for offset, mask in enumerate((3, 5, 6)):
        dest = WORK + 6 + offset
        g.ccx(prep, *(source + j for j in g.bit_ids(mask)), dest)
        low_words[mask] = dest
    low_words[7] = WORK + 9
    g.ccx(prep, low_words[3], source + 2, low_words[7])
    tape.extend(prep)
    for high in range(8):
        controls = [source + 3 + j for j in g.bit_ids(high)]
        ready = []
        if len(controls) == 3:
            g.ccx(ready, *controls[:2], WORK + 10)
            controls = [WORK + 10, controls[2]]
        if len(controls) == 2:
            g.ccx(ready, *controls, WORK + 11)
            controls = [WORK + 11]
        tape.extend(ready)
        for low in range(8):
            image = groups.get(high * 8 + low, 0)
            if image:
                toggle_terms(tape, controls + ([low_words[low]] if low else []), image << result)
        tape.extend(reversed(ready))
    tape.extend(reversed(prep))


def gf8_codec():
    ordered = sorted(x for x in SUB if g.power(x, 8) == x)
    span, basis = {0: 0}, []
    for x in ordered:
        if x not in span:
            bit = 1 << len(basis)
            basis.append(x)
            span.update({y ^ x: code | bit for y, code in list(span.items())})
    assert len(basis) == 3
    return basis, span


def gf8_tensor(basis, coord):
    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    rows = {}
    for l in range(1, 8):
        s = sum(1 << k for k, (i, j) in enumerate(pairs) if l >> i & l >> j & 1)
        mask = 1 << l
        while s:
            high = s.bit_length() - 1
            if high not in rows:
                rows[high] = (s, mask)
                break
            old, coef = rows[high]
            s, mask = s ^ old, mask ^ coef
    outputs = [0] * 8
    for bit in range(3):
        s = sum(1 << k for k, (i, j) in enumerate(pairs) if coord[g.mul(basis[i], basis[j])] >> bit & 1)
        mask = 0
        while s:
            row, coef = rows[s.bit_length() - 1]
            mask ^= coef
            s ^= row
        for i in g.bit_ids(mask):
            outputs[i] ^= basis[bit]
    return [(i, v) for i, v in enumerate(outputs) if v]


@cache
def product_coefficients(with_norm):
    basis, small = gf8_codec()
    z = next(x for x in SUB if g.power(x, 8) ^ x == 1)
    nz = g.mul(z, z ^ 1)
    coords = {a ^ g.mul(z, b): lo | hi << 3 for a, lo in small.items() for b, hi in small.items()}
    encoded = lambda m, values: sum(((coords[v] & m).bit_count() & 1) << i for i, v in enumerate(values))
    right_bases = tuple(g.power(x, 2) ^ x for x in SUB_BASIS) if with_norm else SUB_BASIS
    terms = []
    for form, val in gf8_tensor(basis, small):
        for mask, out in ((form, g.mul(val, z ^ 1)), (form << 3, g.mul(nz, val)),
                          (form | form << 3, g.mul(z, val))):
            left, right = encoded(mask, SUB_BASIS), encoded(mask, right_bases)
            if right:
                terms.append((left, right, SUB_INDEX[out]))
    for i, a in enumerate(SUB_BASIS):
        for j, b in enumerate(right_bases):
            actual = g.xors(v for left, right, v in terms if left >> i & right >> j & 1)
            assert actual == SUB_INDEX[g.mul(a, b)]
    return terms


def product6(tape, a, b, target, condition=None, with_norm=False):
    for left, right, mask in product_coefficients(with_norm):
        x_id, *xs = (a + i for i in g.bit_ids(left))
        y_id, *ys = (b + i for i in g.bit_ids(right))
        for bit in xs:
            g.cx(tape, bit, x_id)
        for bit in ys:
            g.cx(tape, bit, y_id)
        controls = [x_id, y_id]
        if condition is not None:
            controls.append(condition)
        toggle_terms(tape, controls, mask << target)
        for bit in reversed(ys):
            g.cx(tape, bit, y_id)
        for bit in reversed(xs):
            g.cx(tape, bit, x_id)
    if with_norm:
        for i, base in enumerate(SUB_BASIS):
            toggle_terms(tape, [a + i, condition], SUB_INDEX[g.mul(base, DELTA)] << target)


def swap_six(tape, a, b, flag):
    for i in range(6):
        g.qswap(tape, a + i, b + i, flag)


def scale_by_base(tape, value, scale, divide):
    """Apply value *= scale^(+/-1) if FLAG, using both six-bit work halves."""
    inverse6_xor(tape, scale, WORK)
    source = WORK if divide else scale
    product6(tape, value, source, WORK + 6)
    swap_six(tape, value, WORK + 6, FLAG)
    swap_six(tape, scale, WORK, FLAG)
    product6(tape, value, source, WORK + 6)
    swap_six(tape, scale, WORK, FLAG)
    inverse6_xor(tape, scale, WORK)


def inverse6_in_place(tape, word):
    inverse6_xor(tape, word, WORK)
    swap_six(tape, word, WORK, FLAG)
    inverse6_xor(tape, word, WORK)


def inverse_body(tape, word):
    """If CONTROL, replace x by x^-1 (0 maps to 0); restore all work lines."""
    coordinates = []
    g.linear(coordinates, CODEC_ROWS, range(word, word + BITS))
    tape.extend(coordinates)
    a, b = word, word + 6
    predicate = []
    zero(predicate, list(range(b, b + 6)), [CONTROL], FLAG)
    tape.extend(predicate)       # active and b=0
    inverse6_in_place(tape, a)
    g.cx(tape, CONTROL, FLAG)    # active and b!=0
    scale_by_base(tape, a, b, divide=True)
    inverse6_in_place(tape, b)

    # b is now 1/b, a is the ratio r. Divide b by the nonzero tower norm
    # r^2+r+delta. Use the original norm only in the active erase term.
    inverse6_xor(tape, a, WORK, of_norm=True)
    product6(tape, b, WORK, WORK + 6)
    swap_six(tape, b, WORK + 6, FLAG)
    product6(tape, b, WORK, WORK + 6)
    product6(tape, b, WORK, WORK + 6, FLAG)
    product6(tape, b, a, WORK + 6, FLAG, with_norm=True)
    inverse6_xor(tape, a, WORK, of_norm=True)

    for bit in g.bit_ids(ONE):
        g.cx(tape, FLAG, a + bit)
    scale_by_base(tape, a, b, divide=False)
    g.cx(tape, CONTROL, FLAG)
    tape.extend(reversed(predicate))
    tape.extend(reversed(coordinates))


def projective_reciprocal(tape, word, infinity):
    zero(tape, list(range(word, word + 12)), [CONTROL], infinity)
    inverse_body(tape, word)
