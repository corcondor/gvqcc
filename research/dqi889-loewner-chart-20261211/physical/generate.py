"""KickMix 1.0.0 compiler for the protected two-coset and carrier interfaces.

The 42-term GF(4096) tensor is the symmetric tensor used in #620/#625.
The split and transposed middle product are the #213/#676 construction.
Only public field constants determine the emitted gates.
"""
from argparse import ArgumentParser
from functools import cache, reduce
from hashlib import sha256
from itertools import combinations
import json
from operator import xor
from pathlib import Path

import kickmix as km

N, BITS, ORDER = 35, 12, 4095
WIDTH = 2 * N * BITS
RANK42 = (
    112, 135, 197, 330, 332, 419, 484, 668, 678, 731, 831, 866,
    1040, 1488, 1587, 1592, 1634, 1704, 1803, 1868, 1890, 1906, 2054, 2224,
    2380, 2480, 2582, 2608, 2640, 2709, 2765, 2838, 2916, 2919, 2940, 2981,
    3029, 3040, 3188, 3326, 3420, 4050,
)


def bit_ids(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def shift_product(a, b):
    product = 0
    while b:
        if b & 1:
            product ^= a
        b >>= 1
        a <<= 1
        if a & 4096:
            a ^= 0x1053
    return product


EXP, LOG = [1], [0] * 4096
for _ in range(1, ORDER):
    EXP.append(shift_product(EXP[-1], 2))
assert len(set(EXP)) == ORDER
for index, x in enumerate(EXP):
    LOG[x] = index
EXP *= 2
A = tuple(EXP[117 * i] for i in range(N))
B = tuple(EXP[117 * i + 1] for i in range(N))
ALPHA, BETA = 1, EXP[35]
DELTA = ALPHA ^ BETA
U = tuple(i * BITS for i in range(N))
ROTATING = tuple(i * BITS for i in range(N, 2 * N))


def mul(a, b):
    return EXP[LOG[a] + LOG[b]] if a and b else 0


def power(a, k):
    return EXP[(LOG[a] * k) % ORDER] if a else int(k == 0)


def xors(values):
    return reduce(xor, values, 0)


def tensor():
    pairs = [(i, j) for i in range(BITS) for j in range(i, BITS)]
    pivots = {}
    for i, v in enumerate(RANK42):
        form = sum(1 << k for k, (a, b) in enumerate(pairs) if (v >> a & 1) and (v >> b & 1))
        coordinate = 1 << i
        while form.bit_length() - 1 in pivots:
            p, c = pivots[form.bit_length() - 1]
            form ^= p
            coordinate ^= c
        assert form
        pivots[form.bit_length() - 1] = (form, coordinate)

    def coefficients(bit):
        form = sum(1 << k for k, (a, b) in enumerate(pairs) if mul(1 << a, 1 << b) >> bit & 1)
        coordinate = 0
        while form:
            p, c = pivots[form.bit_length() - 1]
            form ^= p
            coordinate ^= c
        return coordinate

    columns = [coefficients(i) for i in range(BITS)]
    result = tuple((v, sum((c >> i & 1) << j for j, c in enumerate(columns)))
                   for i, v in enumerate(RANK42))
    for i in range(BITS):
        for j in range(BITS):
            assert xors(z for v, z in result if (v >> i & 1) and (v >> j & 1)) == mul(1 << i, 1 << j)
    return result


TENSOR = tensor()


@cache
def constant_rows(c):
    return tuple(sum((mul(1 << j, c) >> i & 1) << j for j in range(BITS))
                 for i in range(BITS))


def form_rows(terms):
    terms = tuple(terms)
    return tuple(xors(constant_rows(c)[i] << start for start, c in terms)
                 for i in range(BITS))


def ccx(tape, a, b, target):
    tape.append(f"CCX q{a} q{b} q{target}\n")


def cx(tape, a, b):
    tape.append(f"CX q{a} q{b}\n")


def x_const(tape, start, c):
    tape.extend(f"X q{start + i}\n" for i in bit_ids(c))


def spread_product(tape, a, b, mask):
    """XOR a*b into the listed dirty targets with one CCX."""
    first, *rest = bit_ids(mask)
    for q in rest:
        cx(tape, first, q)
    ccx(tape, a, b, first)
    for q in reversed(rest):
        cx(tape, first, q)


def product(tape, left, right, output):
    """XOR one field product of two disjoint linear forms into a linear image."""
    left_rows, right_rows = form_rows(left), form_rows(right)
    assert not (set(s for s, _ in left) & set(s for s, _ in right))
    for form, result in TENSOR:
        a, *ar = bit_ids(xors(left_rows[i] for i in bit_ids(form)))
        b, *br = bit_ids(xors(right_rows[i] for i in bit_ids(form)))
        target = xors(mul(c, result) << s for s, c in output)
        for q in ar:
            cx(tape, q, a)
        for q in br:
            cx(tape, q, b)
        spread_product(tape, a, b, target)
        for q in reversed(br):
            cx(tape, q, b)
        for q in reversed(ar):
            cx(tape, q, a)


def add_constant_product(tape, src, dst, c, control=None):
    for i in range(BITS):
        mask = mul(1 << i, c) << dst
        if control is None:
            for q in bit_ids(mask):
                cx(tape, src + i, q)
        elif mask:
            spread_product(tape, control, src + i, mask)


def qswap(tape, a, b, control=None):
    if control is None:
        tape.append(f"SWAP q{a} q{b}\n")
    else:
        cx(tape, b, a)
        ccx(tape, control, a, b)
        cx(tape, b, a)


def linear(tape, rows, wires, control=None):
    """Synthesize an invertible binary matrix via row elimination."""
    rows = list(rows)
    undo = []
    for j in range(len(rows)):
        pivot = next(i for i in range(j, len(rows)) if rows[i] >> j & 1)
        if pivot != j:
            rows[pivot], rows[j] = rows[j], rows[pivot]
            undo.append((j, pivot, True))
        for i, row in enumerate(rows):
            if i != j and row >> j & 1:
                rows[i] ^= rows[j]
                undo.append((j, i, False))
    assert all(row == 1 << i for i, row in enumerate(rows))
    for a, b, swap in reversed(undo):
        if swap:
            qswap(tape, wires[a], wires[b], control)
        elif control is None:
            cx(tape, wires[a], wires[b])
        else:
            ccx(tape, control, wires[a], wires[b])


def evaluate_frame(points):
    tape = []
    rows = [row for x in points for row in form_rows(
        (i * BITS, power(x, N - 1 - i)) for i in range(N)
    )]
    linear(tape, rows, range(N * BITS, WIDTH))
    return tape


def protected_frames():
    eval_a, eval_b = evaluate_frame(A), evaluate_frame(B)
    raw_a = []
    a_b = list(reversed(eval_a))
    for u, r in zip(U, ROTATING):
        add_constant_product(raw_a, u, r, BETA)
        add_constant_product(a_b, u, r, DELTA)
    raw_a.extend(eval_a)
    a_b.extend(eval_b)
    return raw_a, a_b, eval_b


@cache
def lagrange(size):
    polys = []
    for x in range(size):
        coeff, scale = [1], 1
        for y in range(size):
            if y != x:
                coeff = [mul(coeff[0], y)] + [
                    coeff[i - 1] ^ mul(coeff[i], y) for i in range(1, len(coeff))
                ] + [coeff[-1]]
                scale = mul(scale, x ^ y)
        polys.append([mul(c, power(scale, -1)) for c in coeff])
    # Coefficient certificate of every interpolation row.
    for k in range(size):
        for j in range(size):
            assert xors(mul(power(x, k), p[j]) for x, p in enumerate(polys)) == int(k == j)
    return polys


def numerator():
    tape = []

    def update(start, size):
        if size <= 1:
            return
        l = size // 2
        update(start + l, size - l)
        for x, coeff in enumerate(lagrange(size - 1)):
            a = [(U[start + i], power(x, l - 1 - i)) for i in range(l)]
            b = [(ROTATING[i], c) for i, c in enumerate(coeff)]
            out = [(U[start + l + j], power(x, j)) for j in range(size - l)]
            product(tape, a, b, out)
        update(start, l)

    update(0, N)
    assert sum(g.startswith("CCX") for g in tape) == 6174
    return tape


def right_scale():
    tape = []
    for start in U + ROTATING:
        linear(tape, constant_rows(DELTA), range(start, start + BITS))
    return tape


def left_accumulate():
    tape = []
    for i in range(2):
        for j in range(2):
            product(tape, [(BITS * (2 * i + j), 1)], [(BITS * (4 + j), 1)],
                    [(BITS * (6 + i), 1)])
    return tape


def toggle_if_zero(tape, controls, borrowed, target):
    """Multi-negative control with borrowed lines restored for any input."""
    assert len(controls) == len(borrowed) + 2
    for q in controls:
        tape.append(f"X q{q}\n")
    ladder = []
    left, right = controls[:2]
    for scratch, ctl in zip(borrowed, controls[2:]):
        ccx(ladder, left, right, scratch)
        left, right = scratch, ctl
    for prefix in (ladder, ladder[1:]):
        tape.extend(prefix)
        spread_product(tape, left, right, target)
        tape.extend(reversed(prefix))
    for q in controls:
        tape.append(f"X q{q}\n")


def carrier_to_locator(eval_b, use_ring_scaling):
    """The right second-column residue, computed without a left-half merge."""
    tape = []
    for start in ROTATING:
        linear(tape, constant_rows(DELTA), range(start, start + BITS))
    tape.extend(reversed(eval_b))
    ascending = ROTATING[::-1]
    for bit in range(6):
        shift = 1 << bit
        control = WIDTH + bit
        if use_ring_scaling:
            for start in ascending[-shift:]:
                linear(tape, constant_rows(BETA), range(start, start + BITS), control)
        seen = set()
        for i in range(N):
            if i in seen:
                continue
            seen.add(i)
            j = (i + shift) % N
            while j != i:
                seen.add(j)
                for k in range(BITS):
                    qswap(tape, ascending[i] + k, ascending[j] + k, control)
                j = (j + shift) % N
    if use_ring_scaling:
        x_const(tape, ascending[0], BETA)
    else:
        # Valid input: P monic degree 35-s, 0 <= s <= 35. For s>0,
        # only the implicit leading 1 wraps, independently of the coset.
        # For s=0, the residue of P has already folded X^35 into beta.
        x_const(tape, ascending[0], 1)
        toggle_if_zero(tape, list(range(WIDTH, WIDTH+6)), list(range(4)),
                       (BETA ^ 1) << ascending[0])
    return tape


def frobenius_product(tape, a, ka, b, kb, dst):
    for mask, result in TENSOR:
        a_mask = sum(((power(1 << i, 1 << ka) & mask).bit_count() & 1) << i for i in range(BITS))
        b_mask = sum(((power(1 << i, 1 << kb) & mask).bit_count() & 1) << i for i in range(BITS))
        x, *xs = (a + i for i in bit_ids(a_mask))
        y, *ys = (b + i for i in bit_ids(b_mask))
        for q in xs:
            cx(tape, q, x)
        for q in ys:
            cx(tape, q, y)
        spread_product(tape, x, y, result << dst)
        for q in reversed(ys):
            cx(tape, q, y)
        for q in reversed(xs):
            cx(tape, q, x)


@cache
def subfield_codec():
    span = {0: 0}
    basis = []
    for x in range(1, 4096):
        if power(x, 64) == x and x not in span:
            bit = 1 << len(basis)
            basis.append(x)
            span.update({y ^ x: c | bit for y, c in list(span.items())})
    assert len(basis) == 6 and len(span) == 64
    return tuple(basis), span


def norm_inverse(tape, a, result, u, v):
    """Clean 12-bit field inverse with zero mapped to zero and 24 work bits."""
    basis, index = subfield_codec()

    def compress_power(z):
        return index[power(z, 65)]

    # n = a^65 is in GF64. Synthesize the 12-to-6 quadratic norm.
    norm = []
    values = [compress_power(1 << i) for i in range(BITS)]
    for i, value in enumerate(values):
        for j in bit_ids(value):
            cx(norm, a + i, u + j)
    for i, j in combinations(range(BITS), 2):
        mask = compress_power((1 << i) | (1 << j)) ^ values[i] ^ values[j]
        if mask:
            spread_product(norm, a + i, a + j, mask << u)
    tape.extend(norm)
    # Inverse represented by its Boolean polynomial on the six-bit subfield.
    # Conjugate each conjunction with a clean temporary chain in u[6:10].
    decode = [xors(basis[j] for j in bit_ids(i)) for i in range(64)]
    anf = [power(x, 62) for x in decode]
    for j in range(6):
        for i in range(64):
            if i >> j & 1:
                anf[i] ^= anf[i ^ (1 << j)]
    reciprocal = []
    for i, value in enumerate(anf):
        if not value:
            continue
        controls = [u + j for j in bit_ids(i)]
        if len(controls) == 1:
            for j in bit_ids(value):
                cx(reciprocal, controls[0], v + j)
            continue
        a0, a1, *remaining = controls
        ladder = []
        for j, ctl in enumerate(remaining):
            ccx(ladder, a0, a1, u + 6 + j)
            a0, a1 = u + 6 + j, ctl
        reciprocal.extend(ladder)
        spread_product(reciprocal, a0, a1, value << v)
        reciprocal.extend(reversed(ladder))
    tape.extend(reciprocal)
    frobenius_product(tape, a, 6, v, 0, result)
    tape.extend(reversed(reciprocal))
    tape.extend(reversed(norm))


def nonzero(tape, source, scratch, flag):
    """Compute OR(source[0:12]) into flag, leaving the scratch clean."""
    gates = []
    x_const(gates, source, 4095)
    first, second = source, source + 1
    for j in range(BITS - 2):
        ccx(gates, first, second, scratch + j)
        first, second = scratch + j, source + 2 + j
    tape.extend(gates)
    ccx(tape, first, second, flag)
    tape.append(f"X q{flag}\n")
    tape.extend(reversed(gates))

def clear_padding_shift():
    """XOR the locator's zero-root multiplicity into its six-bit shift register.

    Dirty prefix products of the coefficient-zero flags are applied twice:
    first with, then without, the first conjunction of the chain.
    """
    ascending = ROTATING[::-1]
    flags = list(range(WIDTH + 6, WIDTH + 6 + N))
    available = list(range(WIDTH + 6 + N, WIDTH + 49))
    prepare = []
    for i, (start, flag) in enumerate(zip(ascending, flags)):
        if i < N - 2:
            clean = available + flags[-2:]
            # Reuse the last two flags as clean temporary lines until needed.
            empty = []
            controls = list(range(start, start + BITS))
            for q in controls:
                empty.append(f"X q{q}\n")
            a, b = controls[:2]
            for anc, ctl in zip(clean, controls[2:]):
                ccx(empty, a, b, anc)
                a, b = anc, ctl
            prepare.extend(empty)
            ccx(prepare, a, b, flag)
            prepare.extend(reversed(empty))
        else:
            toggle_if_zero(prepare, list(range(start, start + BITS)),
                           list(range(BITS - 2)), 1 << flag)

    result = prepare.copy()
    cx(result, flags[0], WIDTH)  # gray difference 1^0
    borrowed = list(range(N-2))  # dirty protected U; restored after each pass
    first = []
    ccx(first, flags[0], flags[1], borrowed[0])
    for include_first in (True, False):
        chain = first.copy() if include_first else []
        result.extend(chain)
        for k in range(2, N):
            anc = borrowed[k-2]
            if k > 2:
                ccx(result, borrowed[k-3], flags[k-1], anc)
                chain.append(result[-1])
            for j in bit_ids(k ^ (k-1)):
                cx(result, anc, WIDTH + j)
        spread_product(result, borrowed[-1], flags[-1], (N ^ (N-1)) << WIDTH)
        result.extend(reversed(chain))
    result.extend(reversed(prepare))
    return result


def phase(start, count, mask_start=0):
    return [f"Z q{start+i} if b{mask_start+i}\n" for i in range(count)]


def loewner_phase(raw_a, a_b):
    """Apply the transpose of all 1,225 divided differences to public mask bits."""
    public = N * N * BITS
    dual = []
    for i, x in enumerate(A):
        for j, y in enumerate(B):
            c = power(x ^ y, -1)
            input_base = BITS * (N*i+j)
            for bit in range(BITS):
                for k in bit_ids(mul(1 << bit, c)):
                    dual.append(f"BIT_INVERT b{public+BITS*i+bit} if b{input_base+k}\n")
                    dual.append(f"BIT_INVERT b{public+BITS*(N+j)+bit} if b{input_base+k}\n")
    return (dual + raw_a + phase(N*BITS,N*BITS,public) + a_b
            + phase(N*BITS,N*BITS,public+N*BITS) + a_b[::-1] + raw_a[::-1] + dual[::-1])


def leaf(raw_a, a_b):
    p, recip, a, b, flag = WIDTH, WIDTH + 12, WIDTH + 24, WIDTH + 36, WIDTH + 48
    prepare = raw_a.copy()
    add_constant_product(prepare, ROTATING[0], p, 1)
    prepare.extend(a_b)
    norm_inverse(prepare, p, recip, a, b)
    nonzero(prepare, p, a, flag)

    def image(i):
        t, delta = ROTATING[i], A[0] ^ B[i]
        gates = []
        # Pivot row 1 when t_A(1) != 0, row 0 when it is zero.
        x_const(gates, a, delta)
        for j in bit_ids(delta ^ 1):
            cx(gates, flag, a + j)
        product(gates, [(recip, 1)], [(t, 1)], [(a, 1)])
        add_constant_product(gates, t, b, 1)
        add_constant_product(gates, t, b, delta ^ 1, flag)
        return gates

    stream = []
    for i in range(N):
        gates = image(i)
        stream.extend(gates + phase(a, 24, i * 24) + gates[::-1])
    return prepare + image(0), prepare + stream + prepare[::-1], prepare, image


def emit(path, gates, qubits, bits):
    kmx = path.with_suffix(".kmx")
    with kmx.open("w", encoding="ascii", newline="\n") as stream:
        stream.write('REGISTER r0 "data"\n')
        stream.writelines(f"APPEND_TO_REGISTER q{i} r0\n" for i in range(qubits))
        if bits:
            stream.write('REGISTER r1 "public_mask"\n')
            stream.writelines(f"APPEND_TO_REGISTER b{i} r1\n" for i in range(bits))
        stream.writelines(gates)
    circuit = km.Circuit.from_file(kmx, format="kmx")
    circuit.to_file(path, format="kmb")
    kmx.unlink()
    statistics = circuit.operation_statistics()
    assert (circuit.num_qubits, circuit.num_bits) == (qubits, bits)
    return {
        "sha256": sha256(path.read_bytes()).hexdigest(), "bytes": path.stat().st_size,
        "qubits": qubits, "classical_bits": bits, "instructions": len(gates),
        "paid": statistics.num_toffoli_like, "operations": dict(statistics.items()),
    }


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    out = cli.parse_args().directory
    out.mkdir(parents=True, exist_ok=True)
    raw_a, a_b, eval_b = protected_frames()
    shift = carrier_to_locator(eval_b, use_ring_scaling=False)
    ring_shift = carrier_to_locator(eval_b, use_ring_scaling=True)
    num = numerator()
    release_shift = clear_padding_shift()
    leaf_forward, leaf_phase, prepare, image = leaf(raw_a, a_b)
    tapes = [
        ("raw_to_a", raw_a, WIDTH, 0),
        ("a_to_b", a_b, WIDTH, 0),
        ("chart_phase", raw_a + phase(0, WIDTH) + a_b + phase(N * BITS, N * BITS, WIDTH)
         + a_b[::-1] + raw_a[::-1], WIDTH, WIDTH + N * BITS),
        ("loewner_phase", loewner_phase(raw_a, a_b), WIDTH, N*N*BITS+WIDTH),
        ("numerator", num, WIDTH, 0),
        ("numerator_inverse", num[::-1], WIDTH, 0),
        ("right_carrier_scale", right_scale(), WIDTH, 0),
        ("left_carrier_accumulate", left_accumulate(), 96, 0),
        ("carrier_to_locator_ring", ring_shift, WIDTH + 6, 0),
        ("carrier_to_locator", shift, WIDTH + 6, 0),
        ("carrier_phase", shift + num + phase(0, WIDTH) + num[::-1] + shift[::-1], WIDTH + 6, WIDTH),
        ("carrier_to_clean_locator", shift + release_shift, WIDTH + 49, 0),
        ("clean_locator_phase", shift + release_shift + num + phase(0, WIDTH)
         + num[::-1] + release_shift[::-1] + shift[::-1], WIDTH + 49, WIDTH),
        ("leaf_forward", leaf_forward, WIDTH + 49, 0),
        ("leaf_phase", leaf_phase, WIDTH + 49, 24 * N),
    ]
    parts = {
        "clear_shift_paid": sum(g.startswith("CCX") for g in release_shift),
        "leaf_prepare_paid": sum(g.startswith("CCX") for g in prepare),
        "leaf_right_image_paid": [sum(g.startswith("CCX") for g in image(i)) for i in range(N)],
    }
    rel = {name: emit(out / f"{name}.kmb", gates, qubits, bits)
           for name, gates, qubits, bits in tapes}
    manifest = {"field_modulus": "0x1053", "alpha": ALPHA, "beta": BETA, "delta": DELTA,
                "inputs": {"A": A, "B": B}, "tapes": rel, "parts": parts}
    (out / "build.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="ascii")
    for name, row in rel.items():
        print(name, row["qubits"], row["instructions"], row["paid"], row["sha256"], flush=True)


if __name__ == "__main__":
    main()
