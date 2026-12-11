"""Early reference schedule with a second coefficient lookup for each stripe."""

import math
from fractions import Fraction

from selectors_inv import A, coefficients, shift, zz
from selectors_inv import load as table


def load(g, addr, outputs, values):
    table(g, addr, outputs, values, measure=False)


def constant(g, out, places):
    # Shift the whole constant slice with low two bits of s.
    idx = places[0]
    vec = list(out) + [26, 27, 28]
    shift(g, vec, [22, 23])
    for scale in range(3):
        if (scale & 1) == 0:
            g.x(24)
        if (scale & 2) == 0:
            g.x(25)
        g.ccx(24, 25, 29)
        for i, q in enumerate(vec):
            if idx + 10 - 4 * scale - i <= 0:
                continue
            zz(g, 29, q, 30, idx + 10 - 4 * scale - i)
        g.erase(24, 25, 29)
        if (scale & 2) == 0:
            g.x(25)
        if (scale & 1) == 0:
            g.x(24)
    # explicit reverse to avoid inverting erased products
    for b, q in [(1, 23), (0, 22)]:
        n = len(vec)
        d = 1 << b
        for start in range(math.gcd(n, d)):
            i = (start - d) % n
            while i != start:
                g.cswap(q, vec[start], vec[i])
                i = (i - d) % n


def linear(g, out, places, cut):
    # s>=8 implies x<64, hence D=0. No need for s bit 3.
    vec = list(range(15)) + list(range(26, 33))
    shift(g, vec, [22, 23, 24])
    for q, b in zip(out, places):
        for i, d in enumerate(vec):
            exp = b + 31 - i
            if exp <= cut:
                zz(g, q, d, 33, exp, -1)
    reverse_shift(g, vec, [22, 23, 24])


def reverse_shift(g, vec, controls):
    n = len(vec)
    for b, q in reversed(list(enumerate(controls))):
        d = 1 << b
        for start in range(math.gcd(n, d)):
            i = (start - d) % n
            while i != start:
                g.cswap(q, vec[start], vec[i])
                i = (i - d) % n


def quadratic(g, out, places, cut):
    # Shift both factors by floor(s/2) and fold s mod 2 into the coefficient.
    vec = list(range(15)) + list(range(26, 29))
    shift(g, vec, [23, 24])
    for i, d in enumerate(vec):
        if places[-1] + 52 - i - (len(vec) - 1) - 1 > cut:
            continue
        g.ccx(out[0], d, 29) if len(out) == 1 else None
        for q, b in zip(out, places):
            if len(out) > 1:
                g.ccx(q, d, 29)
            if b + 52 - 2 * i <= cut:
                g.z(29, Fraction(1, 1 << (b + 52 - 2 * i)))
            for j in range(i + 1, len(vec)):
                exp = b + 51 - i - j
                if exp <= cut:
                    zz(g, 29, vec[j], 30, exp)
            if len(out) > 1:
                g.erase(q, d, 29)
        if len(out) == 1:
            g.erase(out[0], d, 29)
    reverse_shift(g, vec, [23, 24])


def emit(g, bits=(29, 24, 17), cut=45):
    for r in range(3):
        addr = A + ((22,) if r == 2 else ())
        coeff = [coefficients(i, r, bits[r]) for i in range(1 << len(addr))]
        width = [3, 2, 2][r]
        for lsb in range(0, max(coeff).bit_length(), width):
            size = min(width, max(coeff).bit_length() - lsb)
            places = [bits[r] - lsb - k for k in range(size)]
            outputs = list(range(36 - size, 36))
            table = [(v >> lsb) & ((1 << size) - 1) for v in coeff]
            load(g, addr, outputs, table)
            if r == 0:
                constant(g, outputs, places)
            elif r == 1:
                linear(g, outputs, places, cut)
            else:
                quadratic(g, outputs, places, cut)
            load(g, addr, outputs, table)
