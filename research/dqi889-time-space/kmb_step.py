"""Emit real KickMix gates for a valuation-coherent packed Padé step.

The symmetric GF(4096) multiplication forms are from GVQCC #620/#625.
The factor recurrence uses the characteristic-two Fermat product identity.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import file_digest
from itertools import combinations
from math import gcd
import json
from pathlib import Path

import kickmix as km

from packed import BITS, SIZE, fermat_strides, grow, mul, power, xor_all


FORMS = (
    112, 135, 197, 330, 332, 419, 484, 668, 678, 731, 831, 866,
    1040, 1488, 1587, 1592, 1634, 1704, 1803, 1868, 1890, 1906, 2054, 2224,
    2380, 2480, 2582, 2608, 2640, 2709, 2765, 2838, 2916, 2919, 2940, 2981,
    3029, 3040, 3188, 3326, 3420, 4050,
)


def ones(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


@cache
def tensor():
    """Recover the output vectors and independently verify all 144 basis pairs."""
    pairs = tuple((i, j) for i in range(BITS) for j in range(i, BITS))
    pivots = {}

    def solve(value, coefficients):
        while value.bit_length() - 1 in pivots:
            old, coordinates = pivots[value.bit_length() - 1]
            value ^= old
            coefficients ^= coordinates
        return value, coefficients

    for k, form in enumerate(FORMS):
        row = sum(1 << at for at, (i, j) in enumerate(pairs)
                  if ((form >> i) & (form >> j)) & 1)
        value, coordinates = solve(row, 1 << k)
        assert value
        pivots[value.bit_length() - 1] = value, coordinates
    output = [0] * len(FORMS)
    for bit in range(BITS):
        row = sum(1 << at for at, (i, j) in enumerate(pairs) if mul(1 << i, 1 << j) >> bit & 1)
        remainder, coords = solve(row, 0)
        assert remainder == 0
        for k in ones(coords):
            output[k] |= 1 << bit
    result = tuple(zip(FORMS, output))
    for i in range(BITS):
        for j in range(BITS):
            assert mul(1 << i, 1 << j) == xor_all(
                v for form, v in result if ((form >> i) & (form >> j)) & 1
            )
    return result


class Tape:
    def __init__(self, out):
        self.out = out
        self.counts = Counter()

    def gate(self, op, *qubits, bit=None):
        targets = " ".join(f"q{x}" for x in qubits)
        if op == "HMR":
            suffix = f" b{bit}"
        elif op == "BIT_STORE0":
            suffix = f"b{bit}"
        else:
            suffix = f" if b{bit}" if bit is not None else ""
        self.out.write(f"{op} {targets}{suffix}\n")
        self.counts[op] += 1

    def x(self, q):
        self.gate("X", q)

    def cx(self, a, b):
        assert a != b
        self.gate("CX", a, b)

    def ccx(self, a, b, target):
        assert len({a, b, target}) == 3
        self.gate("CCX", a, b, target)

    def swap(self, a, b, control=None):
        if control is None:
            self.gate("SWAP", a, b)
        else:
            self.cx(b, a)
            self.ccx(control, a, b)
            self.cx(b, a)

    def register(self, index, name, prefix, start, stop):
        self.out.write(f'REGISTER r{index} "{name}"\n')
        self.out.writelines(f"APPEND_TO_REGISTER {prefix}{i} r{index}\n"
                            for i in range(start, stop))

    def mcx(self, controls, target, borrow):
        """Classic dirty ladder. For k >= 3 it uses k-2 arbitrary bits."""
        k = len(controls)
        if k == 0:
            self.x(target)
        elif k == 1:
            self.cx(controls[0], target)
        elif k == 2:
            self.ccx(*controls, target)
        else:
            assert len(borrow) >= k - 2
            scratch = borrow[:k - 2]
            assert len(set(controls + [target] + scratch)) == 2 * k - 1
            ladder = [(controls[0], controls[1], scratch[0])]
            ladder += [(scratch[i - 1], controls[i + 1], scratch[i])
                       for i in range(1, k - 2)]
            for terms in (ladder, ladder[1:]):
                for gate in terms:
                    self.ccx(*gate)
                self.ccx(scratch[-1], controls[-1], target)
                for gate in reversed(terms):
                    self.ccx(*gate)

    def fanout(self, result, function):
        if not result:
            return
        first, *rest = result
        for q in rest:
            self.cx(first, q)
        function(first)
        for q in reversed(rest):
            self.cx(first, q)

    def parity(self, which, target):
        for wire in which:
            self.cx(wire, target)

    def invert_classical(self, target, condition):
        self.out.write(f"BIT_INVERT b{target} if b{condition}\n")
        self.counts["BIT_INVERT"] += 1

    def clear_classical(self, bit):
        self.gate("BIT_STORE0", bit=bit)


@cache
def forms(basis, exponent):
    return tuple(tuple(i for i, v in enumerate(basis)
                       if (power(v, exponent) & form).bit_count() & 1)
                 for form in FORMS)


FIELD_BASIS = tuple(1 << i for i in range(BITS))


def product(tape, a, b, out, copy, *, exponent_a=1, exponent_b=1,
            basis_b=FIELD_BASIS, debt=None, debt_reduce=None, guard=None, method="hmr"):
    """XOR one Frobenius product or pay its HMR debt with the same tensor.

    Sources can overlap each other. The destination must be disjoint.
    debt is the classical location of the first measurement outcome bit.
    """
    for (_, value), left, right in zip(tensor(), forms(FIELD_BASIS, exponent_a),
                                         forms(basis_b, exponent_b)):
        left = [a + i for i in left]
        right = [b + i for i in right]
        if not left or not right:
            continue
        aliased = bool(set(left).intersection(right))
        if aliased:
            tape.parity(right, copy)
            y = copy
            tail = []
        else:
            y, *tail = right
            tape.parity(tail, y)
        x, *more = left
        tape.parity(more, x)
        if debt is not None:
            # One reusable classical parity bit holds the dual contracted mask.
            tape.clear_classical(debt_reduce)
            for i in ones(value):
                tape.invert_classical(debt_reduce, debt + i)
            tape.gate("CZ", x, y, bit=debt_reduce)
        else:
            dest = [out + i for i in ones(value)]
            if guard is None:
                tape.fanout(dest, lambda q: tape.ccx(x, y, q))
            else:
                # One qubit forms x*y. With HMR its debt is conditional CZ.
                assert not aliased and copy not in dest
                tape.ccx(x, y, copy)
                tape.fanout(dest, lambda q: tape.ccx(guard, copy, q))
                if method == "hmr":
                    tape.gate("HMR", copy, bit=0)
                    tape.gate("CZ", x, y, bit=0)
                    tape.clear_classical(0)
                else:
                    tape.ccx(x, y, copy)
        tape.parity(reversed(more), x)
        if aliased:
            tape.parity(right, copy)
        else:
            tape.parity(reversed(tail), y)


def linear_frobenius(tape, src, dst, exponent, guard=None):
    for i in range(BITS):
        targets = [dst + j for j in ones(power(1 << i, exponent))]
        if guard is None:
            for q in targets:
                tape.cx(src + i, q)
        else:
            tape.fanout(targets, lambda q: tape.ccx(guard, src + i, q))


@cache
def subfield():
    basis = []
    code = {0: 0}
    for x in range(1, SIZE):
        if power(x, 64) == x and x not in code:
            code.update({y ^ x: c | (1 << len(basis)) for y, c in code.items()})
            basis.append(x)
    assert len(basis) == 6
    inverse_anf = [0] * 64
    for x, i in code.items():
        inverse_anf[i] = code[power(x, 62)]
    for b in range(6):
        for i in range(64):
            if i >> b & 1:
                inverse_anf[i] ^= inverse_anf[i ^ (1 << b)]
    return tuple(basis), code, inverse_anf


def inversion(tape, src, out, temp, copy, borrow):
    """XOR field inverse into out. Twelve clean bits at temp, with zero fixed."""
    basis, code, anf = subfield()
    norm = [code[power(1 << i, 65)] for i in range(BITS)]

    def compute_norm():
        for i, v in enumerate(norm):
            for j in ones(v):
                tape.cx(src + i, temp + j)
        for i, j in combinations(range(BITS), 2):
            v = code[power((1 << i) | (1 << j), 65)] ^ norm[i] ^ norm[j]
            tape.fanout([temp + k for k in ones(v)], lambda q: tape.ccx(src + i, src + j, q))

    def invert_norm():
        for i, v in enumerate(anf):
            controls = [temp + j for j in ones(i)]
            tape.fanout([temp + 6 + j for j in ones(v)],
                        lambda q: tape.mcx(controls, q, borrow))

    compute_norm()
    invert_norm()
    product(tape, src, temp + 6, out, copy, exponent_a=64, basis_b=basis)
    invert_norm()
    compute_norm()


def clear_product(tape, a, b, temp, copy):
    for j in range(BITS):
        tape.gate("HMR", temp + j, bit=j)
    product(tape, a, b, None, copy, debt=0, debt_reduce=BITS)
    for j in range(BITS + 1):
        tape.clear_classical(j)


def scale_word(tape, wire, factor, inverse, temp, copy, method):
    product(tape, wire, factor, temp, copy)
    for j in range(BITS):
        tape.swap(wire + j, temp + j)
    if method in ("clean", "blocked", "hybrid"):
        clear_product(tape, wire, inverse, temp, copy)
    else:
        product(tape, wire, inverse, temp, copy)


def mcx_paid(controls):
    return 0 if controls < 2 else max(1, 4 * controls - 8)


def checkpoint_plan(n, m):
    """Minimize the exact valuation gate count over at most m checkpoints."""
    # For consecutive checkpoints p and q, read p+1 through q-1 from p.
    # Read q directly from its checkpoint; it costs no CCX.
    def between(p, q):
        return sum(2 * mcx_paid(int(p > 0) + BITS * (j - p))
                   for j in range(p + 1, q))

    @cache
    def solve(start, available):
        best = between(start, n + 1), ()
        if available:
            for end in range(start + 1, n + 1):
                tail, checkpoints = solve(end, available - 1)
                cost = between(start, end) + 2 * mcx_paid(int(start > 0) + BITS * (end - start)) + tail
                best = min(best, (cost, (end,) + checkpoints))
        return best

    return solve(0, m)


def zero_prefix(tape, end, base, target, dirty, parent=None, function=None):
    zeros = list(range(base * BITS, end * BITS))
    controls = zeros if parent is None else [parent] + zeros
    for q in zeros:
        tape.x(q)
    if function is None:
        tape.mcx(controls, target, dirty)
    else:
        tape.fanout(target, lambda q: tape.mcx(controls, q, dirty))
    for q in zeros:
        tape.x(q)


def prepare_checkpoints(tape, n, checkpoints, wires, reverse=False):
    dirty = list(range(n * BITS, 2 * n * BITS))
    entries = list(zip(checkpoints, (0,) + checkpoints, wires, (None,) + wires))
    for end, start, target, parent in (reversed(entries) if reverse else entries):
        zero_prefix(tape, end, start, target, dirty, parent)


def prefix_valuation(tape, n, gap, present, checkpoints, wires):
    """XOR the gap and nonzero predicate, using retained prefix checkpoints."""
    dirty = list(range(n * BITS, 2 * n * BITS))
    saved = dict(zip(checkpoints, wires))
    latest, parent = 0, None
    tape.x(present)
    for j in range(1, n + 1):
        if j in saved:
            latest, parent = j, saved[j]
        new_bits = [gap + k for k in ones(j ^ (j - 1))] if j < n else [
            present, *(gap + k for k in ones(n - 1)),
        ]
        zero_prefix(tape, j, latest, new_bits, dirty, parent, function=True)


def rotate(tape, size, shift, control):
    """Rotate words left, with either a quantum or an unconditional control."""
    for head in range(gcd(size, shift)):
        previous = head
        node = (head + shift) % size
        while node != head:
            for j in range(BITS):
                tape.swap(previous * BITS + j, node * BITS + j, control)
            previous = node
            node = (node + shift) % size


def gate_leq(tape, bits, bound, predicate, target, dirty):
    """XOR predicate & (binary bits <= public bound), by disjoint cubes."""
    if bound >= (1 << len(bits)) - 1:
        tape.cx(predicate, target)
        return
    for pos in range(len(bits) - 1, -2, -1):
        if pos >= 0 and not bound >> pos & 1:
            continue
        indices = range(len(bits) - 1, max(pos, 0) - 1, -1) if pos >= 0 else range(len(bits))
        test = list(indices)
        negative = [i for i in test if i == pos or not bound >> i & 1]
        for i in negative:
            tape.x(bits[i])
        tape.mcx([predicate] + [bits[i] for i in test], target, dirty)
        for i in negative:
            tape.x(bits[i])


def row_update(tape, stride, index, guard, copy, temp, method, loan, lower=0):
    pairs = [(index - stride * h, h) for h in range(1, index // stride + 1)
             if max(index - stride * h, h) >= lower]
    if not pairs:
        return
    if method == "clean" or loan is not None:
        target = temp if loan is None else loan

        def polynomial(debt=None):
            for a, b in pairs:
                if a:
                    product(tape, a * BITS, b * BITS, target, copy,
                            exponent_b=stride, debt=debt, debt_reduce=BITS)
                elif debt is None:
                    linear_frobenius(tape, b * BITS, target, stride)
                else:
                    for j in range(BITS):
                        for k in ones(power(1 << j, stride)):
                            tape.gate("Z", b * BITS + j, bit=debt + k)

        if loan is not None:
            for j in range(BITS):
                tape.ccx(guard, target + j, index * BITS + j)
        polynomial()
        for j in range(BITS):
            tape.ccx(guard, target + j, index * BITS + j)
        if loan is None:
            for j in range(BITS):
                tape.gate("HMR", target + j, bit=j)
            polynomial(debt=0)
            for j in range(BITS + 1):
                tape.clear_classical(j)
        else:
            polynomial()
        return

    for a, b in pairs:
        if a == 0:
            linear_frobenius(tape, b * BITS, index * BITS, stride, guard)
        elif a == b:
            # Evaluate the exact quadratic ANF in the one source word.
            source = a * BITS
            values = [power((1 << j), 1 + stride) for j in range(BITS)]
            for j, v in enumerate(values):
                tape.fanout([index * BITS + k for k in ones(v)],
                            lambda q: tape.ccx(guard, source + j, q))
            for j, k in combinations(range(BITS), 2):
                v = power((1 << j) | (1 << k), 1 + stride) ^ values[j] ^ values[k]
                if not v:
                    continue
                tape.ccx(source + j, source + k, copy)
                tape.fanout([index * BITS + at for at in ones(v)],
                            lambda q: tape.ccx(guard, copy, q))
                if method == "hmr":
                    tape.gate("HMR", copy, bit=0)
                    tape.gate("CZ", source + j, source + k, bit=0)
                    tape.clear_classical(0)
                else:
                    tape.ccx(source + j, source + k, copy)
        else:
            product(tape, a * BITS, b * BITS, index * BITS, copy,
                    exponent_b=stride, guard=guard, method=method)


@cache
def basis_polys(rank):
    polys = []
    for x in range(rank):
        coeff = [1]
        scale = 1
        for y in range(rank):
            if x != y:
                coeff = grow(coeff, y)
                scale = mul(scale, x ^ y)
        polys.append(tuple(mul(a, power(scale, -1)) for a in coeff))
    for d in range(rank):
        assert all(xor_all(mul(power(x, d), polys[x][i]) for x in range(rank)) == int(d == i)
                   for i in range(rank))
    return tuple(polys)


@cache
def eval_masks(values, exponent, x):
    rows = tuple(tuple(mul(power(1 << i, exponent), power(x, j)) for i in range(BITS))
                 for j in range(len(values)))
    return tuple(tuple(word * BITS + i for word, row in zip(values, rows)
                       for i, val in enumerate(row) if (val & form).bit_count() & 1)
                 for form in FORMS)


def scatter_product(tape, low, high, stride, x, outputs, copy):
    # Both factors can refer to the same coefficients. The clean parity bit
    # keeps the two controls distinct even when their supports intersect.
    left = eval_masks(low, 1, x)
    right = eval_masks(high, stride, x)
    for (form, value), aa, bb in zip(tensor(), left, right):
        if not aa or not bb:
            continue
        del form
        q, *tail = aa
        tape.parity(bb, copy)
        tape.parity(tail, q)
        dest = [BITS * word + i for word, coeff in outputs for i in ones(mul(value, coeff))]
        tape.fanout(dest, lambda target: tape.ccx(q, copy, target))
        tape.parity(reversed(tail), q)
        tape.parity(bb, copy)


@cache
def rectangles(l, m, first, last, stride):
    """Polynomial rectangles for l <= max(j,h) < m, j,h positive."""
    pieces = []
    for j_low, j_high, h_low, h_high in ((max(1, l), m, 1, m), (1, l, max(1, l), m)):
        if j_low >= j_high or h_low >= h_high:
            continue
        for residue in range(stride):
            js = tuple(j for j in range(j_low, j_high) if j % stride == residue
                       and first <= j + stride * (h_high - 1) and j + stride * h_low < last)
            if not js:
                continue
            hs = tuple(h for h in range(h_low, h_high)
                       if first <= js[-1] + stride * h and js[0] + stride * h < last)
            if not hs:
                continue
            origin = js[0] + stride * hs[0]
            rank = len(js) + len(hs) - 1
            outputs = tuple((i, (i - origin) // stride) for i in range(first, last)
                            if i % stride == residue and 0 <= i - origin < stride * rank)
            if outputs:
                pieces.append((js, hs, outputs, rank))
    return tuple(pieces)


def factor_blocked(tape, size, stride, predicate, gap, flag, copy, temp, dirty, optimize=False):
    """Descend outputs before reading them as lower-triangular sources."""
    def control(i):
        gate_leq(tape, gap, size - 1 - i, predicate, flag, dirty)

    def row(i, lower, method):
        if i < stride or all(max(i - stride * h, h) < lower for h in range(1, i // stride + 1)):
            return
        control(i)
        row_update(tape, stride, i, flag, copy, temp, method, None, lower)
        control(i)

    def unguarded_row(i, l):
        for h in range(1, i // stride + 1):
            j = i - stride * h
            if max(j, h) >= l:
                if j:
                    product(tape, j * BITS, h * BITS, i * BITS, copy, exponent_b=stride)
                else:
                    linear_frobenius(tape, h * BITS, i * BITS, stride)

    def point_terms(pieces, dest):
        for a, b, indices, rank in pieces:
            for x, poly in enumerate(basis_polys(rank)):
                outputs = [(dest(i), poly[at]) for i, at in indices if poly[at]]
                if outputs:
                    yield a, b, x, outputs

    def unguarded_merge(l, m, first, last):
        for i in range(first, last):
            if i % stride == 0 and max(1, l) <= i // stride < m:
                linear_frobenius(tape, i // stride * BITS, i * BITS, stride)
        for a, b, x, outputs in point_terms(rectangles(l, m, first, last, stride), int):
            scatter_product(tape, a, b, stride, x, outputs, copy)

    def merge_tile(l, m, first, last, borrow):
        pieces = rectangles(l, m, first, last, stride)
        for i, word in zip(range(first, last), borrow):
            control(i)
            if i % stride == 0 and max(1, l) <= i // stride < m:
                # Terms with j = 0 have the public unit coefficient.
                linear_frobenius(tape, i // stride * BITS, i * BITS, stride, flag)
            if pieces:
                for j in range(BITS):
                    tape.ccx(flag, word * BITS + j, i * BITS + j)
            control(i)
        if not pieces:
            return
        for pass_index in range(2):
            for a, b, x, outputs in point_terms(pieces, lambda i: borrow[i - first]):
                scatter_product(tape, a, b, stride, x, outputs, copy)
            if pass_index == 0:
                for i, word in zip(range(first, last), borrow):
                    control(i)
                    for j in range(BITS):
                        tape.ccx(flag, word * BITS + j, i * BITS + j)
                    control(i)

    def tiles(l, r):
        m = (l + r) // 2
        active = r - m
        # Leave enough of the already processed high half for a dirty loan.
        # No word in that half is a source of this merge.
        tile = active // 2
        start = m if not optimize else max(m, min(r, size // 2 + 1))
        for first in range(start, r, tile):
            last = min(r, first + tile)
            others = tuple(i for i in range(m, r) if not first <= i < last)
            yield first, last, others[:last - first]

    def guard_paid(i):
        bound = size - 1 - i
        if bound >= (1 << len(gap)) - 1:
            return 0
        return mcx_paid(len(gap) + 1) + sum(mcx_paid(len(gap) - pos + 1) for pos in ones(bound))

    def products_paid(pieces):
        return sum(sum(bool(left and right) for left, right in
                       zip(eval_masks(a, 1, x), eval_masks(b, stride, x)))
                   for a, b, x, _ in point_terms(pieces, int))

    @cache
    def plan(l, r):
        direct = 0
        for i in range(l, r):
            js = [i - stride * h for h in range(1, i // stride + 1) if max(i - stride * h, h) >= l]
            if js:
                direct += 42 * sum(j != 0 for j in js)
                if i > size // 2:
                    direct += BITS + 2 * guard_paid(i)
        if r - l <= 4:
            return direct, False
        m = (l + r) // 2
        merge = products_paid(rectangles(l, m, m, min(r, size // 2 + 1), stride))
        for first, last, _ in tiles(l, r):
            pieces = rectangles(l, m, first, last, stride)
            compares = sum(2 * guard_paid(i) for i in range(first, last))
            merge += compares + BITS * sum(i % stride == 0 and max(1, l) <= i // stride < m
                                           for i in range(first, last))
            if pieces:
                merge += 2 * products_paid(pieces) + compares + 2 * BITS * (last - first)
        split = plan(l, m)[0] + plan(m, r)[0] + merge
        return min((direct, False), (split, True))

    def recurse(l, r):
        do_split = plan(l, r)[1] if optimize else r - l > 4
        if not do_split:
            for i in range(r - 1, l - 1, -1):
                if optimize and i <= size // 2:
                    unguarded_row(i, l)
                else:
                    row(i, l, "clean")
            return
        m = (l + r) // 2
        recurse(m, r)
        if optimize:
            unguarded_merge(l, m, m, min(r, size // 2 + 1))
        for first, last, borrow in tiles(l, r):
            merge_tile(l, m, first, last, borrow)
        recurse(l, m)

    old = tape.counts["CCX"]
    recurse(0, size)
    if optimize:
        assert tape.counts["CCX"] - old == plan(0, size)[0]


def first(tape, n, method, checkpoints=()):
    """In-place packed first quotient, all valuations, no host control."""
    size = 2 * n
    data = size * BITS
    width_gap = (n - 1).bit_length()
    gap = data
    present = gap + width_gap
    row = present + 1
    copy = row + 1
    inverse = copy + 1
    temp = inverse + BITS
    checkpoint_wires = tuple(range(temp + BITS, temp + BITS + len(checkpoints)))
    dirty = [q for q in range(data - 6, data)]
    gap_bits = list(range(gap, present))
    parts = {}

    def record(name, func):
        old = tape.counts.copy()
        func()
        parts[name] = dict(tape.counts - old)

    record("make_checkpoints", lambda: prepare_checkpoints(tape, n, checkpoints, checkpoint_wires))
    record("read_valuation", lambda: prefix_valuation(tape, n, gap, present, checkpoints, checkpoint_wires))
    record("align", lambda: [rotate(tape, size, 1 << j, q) for j, q in enumerate(gap_bits)])
    tape.x(present)
    tape.cx(present, 0)
    tape.x(present)
    record("inverse", lambda: inversion(tape, 0, inverse, temp, copy, dirty))

    def scale_words(factor, other):
        for i in range(1, size):
            scale_word(tape, i * BITS, factor, other, temp, copy, method)

    record("normalize", lambda: scale_words(inverse, 0))
    for stride in fermat_strides(size):
        def factor():
            if method in ("blocked", "hybrid"):
                factor_blocked(tape, size, stride, present, gap_bits, row, copy, temp, dirty,
                               optimize=method == "hybrid")
                return
            for i in range(size - 1, stride - 1, -1):
                gate_leq(tape, gap_bits, size - 1 - i, present, row, dirty)
                loan = (size - 1) * BITS if method == "loan" and i < size - 1 else None
                row_update(tape, stride, i, row, copy, temp, "hmr" if method == "loan" else method, loan)
                gate_leq(tape, gap_bits, size - 1 - i, present, row, dirty)
        record(f"stride_{stride}", factor)
    record("denormalize", lambda: scale_words(0, inverse))
    record("erase_inverse", lambda: inversion(tape, 0, inverse, temp, copy, dirty))
    tape.x(present)
    tape.cx(present, 0)
    tape.x(present)
    record("unalign", lambda: [rotate(tape, size, (-1 << j) % size, q)
                              for j, q in reversed(tuple(enumerate(gap_bits)))])
    record("erase_valuation", lambda: prefix_valuation(tape, n, gap, present, checkpoints, checkpoint_wires))
    record("erase_checkpoints", lambda: prepare_checkpoints(tape, n, checkpoints, checkpoint_wires, True))
    return parts


def build(path, n, method, mode, cap=None):
    data = 2 * n * BITS
    core = (n - 1).bit_length() + 3 + 2 * BITS
    if cap is not None and cap < core:
        raise ValueError(f"need at least {core} scratch qubits")
    valuation_paid, checkpoints = checkpoint_plan(n, min(n, cap - core) if cap is not None else 0)
    scratch = core + len(checkpoints)
    width = data + scratch
    classical = (BITS + 1 if method in ("clean", "blocked", "hybrid") else int(method != "unitary"))
    mask = data if mode == "phase" else 0
    temp_path = path.with_suffix(".kmx")
    with temp_path.open("w", encoding="ascii", newline="\n") as stream:
        tape = Tape(stream)
        tape.register(0, "moments", "q", 0, data)
        tape.register(1, "scratch", "q", data, width)
        tape.register(2, "public_mask", "b", 0, mask)
        tape.register(3, "hmr", "b", mask, mask + classical)
        if mask and classical:
            tape = PhaseTape(tape, mask)
        parts = first(tape, n, method, checkpoints)
        differences = ["make_checkpoints", "read_valuation", "erase_valuation", "erase_checkpoints"]
        assert sum(parts[step].get("CCX", 0) for step in differences) == valuation_paid
        if mode == "phase":
            for i in range(data):
                tape.gate("Z", i, bit=i, public=True) if isinstance(tape, PhaseTape) else tape.gate("Z", i, bit=i)
            first(tape, n, method, checkpoints)
        counts = dict(tape.counts)
    circuit = km.Circuit.from_file(temp_path, format="kmx")
    temp_path.unlink()
    circuit.to_file(path, format="kmb")
    static = circuit.operation_statistics()
    assert circuit.num_qubits == width and circuit.num_bits == mask + classical
    assert static.num_toffoli_like == counts.get("CCX", 0)
    with path.open("rb") as stream:
        sha = file_digest(stream, "sha256").hexdigest()
    return {"n": n, "b": BITS, "s": scratch, "s_cap": cap,
            "checkpoints": checkpoints, "valuation_paid": valuation_paid,
            "method": method, "mode": mode,
            "qubits": width, "bits": mask + classical, "paid": static.num_toffoli_like,
            "instructions": sum(counts.values()), "bytes": path.stat().st_size,
            "sha256": sha, "operations": counts, "first": parts}


class PhaseTape(Tape):
    """Remap private HMR bits behind the read-only public mask bank."""
    def __init__(self, tape, mask):
        super().__init__(tape.out)
        self.mask = mask

    def invert_classical(self, target, condition):
        super().invert_classical(target + self.mask, condition + self.mask)

    def gate(self, op, *qubits, bit=None, public=False):
        super().gate(op, *qubits, bit=bit if public or bit is None else bit + self.mask)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--n", type=int, required=True)
    cli.add_argument("--method", choices=("unitary", "hmr", "loan", "clean", "blocked", "hybrid"), required=True)
    cli.add_argument("--mode", choices=("forward", "phase"), default="forward")
    cli.add_argument("--s", type=int, help="maximum clean workspace in qubits")
    args = cli.parse_args()
    assert 2 <= args.n <= 35
    args.directory.mkdir(parents=True, exist_ok=True)
    stem = f"n{args.n}-{args.method}-{args.mode}" + (f"-s{args.s}" if args.s is not None else "")
    row = build(args.directory / (stem + ".kmb"), args.n, args.method, args.mode, args.s)
    (args.directory / (stem + ".json")).write_text(json.dumps(row, indent=2) + "\n")
    print(json.dumps({key: row[key] for key in ("n", "s", "method", "mode", "qubits", "paid",
                                               "instructions", "bytes", "sha256")}), flush=True)


if __name__ == "__main__":
    main()
