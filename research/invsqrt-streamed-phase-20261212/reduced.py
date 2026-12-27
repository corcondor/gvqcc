"""Sparse and dense shift schedules for the direct quadratic."""

from fractions import Fraction

from selectors_inv import A, coefficients, constant, load, shift, zz


def shift_nonzero(g, vec, ctrl, r):
    # D=(x<<[2s+1-p]) mod 2^15. The low 2s bits are always zero.
    # If a shift by d is enabled then s >= r*d, so we need not move
    # positions smaller than 2*r*d. Higher controls run first.
    length = 15
    for b, q in reversed(list(enumerate(ctrl))):
        d = 1 << b
        for i in range(length - 1, 2 * r * d - 1, -1):
            g.cswap(q, vec[i], vec[i + d])
        length += d


def linear(g, out, places, cut, sparse):
    # s>=8 implies x<64, hence D=0. No need for s bit 3.
    vec = list(range(15)) + list(range(26, 33))
    prep = g.mark()
    if sparse:
        shift_nonzero(g, vec, [22, 23, 24], 1)
    else:
        shift(g, vec, [22, 23, 24])
    end = g.mark()
    for q, b in zip(out, places):
        for i, d in enumerate(vec):
            exp = b + 31 - i
            if exp <= cut - max(i - 14, 0):
                zz(g, q, d, 33, exp, -1)
    g.undo(prep, end)


def quadratic(g, out, places, cut, sparse):
    # s >= 8 implies D=0. Shift D left by floor(s/2).
    # Address bit s%2 handles the leftover factor 2.
    vec = list(range(15)) + list(range(26, 29))
    m = g.mark()
    if sparse:
        shift_nonzero(g, vec, [23, 24], 2)
    else:
        shift(g, vec, [23, 24])
    stop = g.mark()
    for i, d in enumerate(vec):
        for q, b in zip(out, places):
            diag = b + 52 - 2 * i
            at = diag <= cut - 2 * max(i - 14, 0)
            cross = [
                (j, b + 51 - i - j)
                for j in range(i + 1, len(vec))
                if i >= 5 * max(j - 14, 0)
                and b + 51 - i - j <= cut - 2 * max(j - 14, 0)
            ]
            if not (at or cross):
                continue
            g.ccx(q, d, 29)
            if at:
                g.z(29, Fraction(1, 1 << diag))
            for j, exp in cross:
                zz(g, 29, vec[j], 30, exp)
            g.erase(q, d, 29)
    g.undo(m, stop)


def emit(g, bits=(27, 19, 13), cut=41, cut1=39, sparse=True):
    for r in range(3):
        addr = A + ((22,) if r == 2 else ())
        coeff = [coefficients(i, r, bits[r]) for i in range(1 << len(addr))]
        width = [3, 2, 2][r]
        old = [0] * len(coeff)
        outputs = list(range(36 - width, 36))
        for lsb in range(0, max(coeff).bit_length(), width):
            size = min(width, max(coeff).bit_length() - lsb)
            places = [bits[r] - lsb - k for k in range(size)]
            table = [(v >> lsb) & ((1 << size) - 1) for v in coeff]
            # Stream directly from one coefficient slice to the next by XOR.
            load(g, addr, outputs, [a ^ b for a, b in zip(table, old)])
            if r == 0:
                constant(g, outputs[:size], places)
            elif r == 1:
                linear(g, outputs[:size], places, cut1, sparse)
            else:
                quadratic(g, outputs[:size], places, cut, sparse)
            old = table
        load(g, addr, outputs, old)
