"""Output-free quadratic phase compiler for the normalized 36-wire ABI."""

import math
from fractions import Fraction

# x = 2**(2*(10-s)+p) * (1 + j/64 + D/2**21)
# D=q0..14, j=q15..20, p=q21, s=q22..25. q26..35 clean.
B = 64
A = tuple(range(15, 22))


def coefficients(idx, r, bits):
    p, j = divmod(idx & 127, B)
    h = 0.5 / B
    c = 1 + (j + 0.5) / B
    a = 1 / math.sqrt((1 << p) * c)
    # Absorb the T3 residual into the slope and translate to the left edge.
    slope = a * (-0.5 / c - 15 * h * h / (64 * c**3))
    quad = 0.375 * a / (c * c)
    val = [a - slope * h + quad * h * h, -slope + 2 * quad * h, quad][r]
    if r == 2:
        val *= 1 << (idx >> 7)
    return round((1 << bits) * val)


def load(g, addr, outputs, table, *, measure=True):
    release = g.erase if measure else g.ccx
    # ANF split 3 + (n-3), four stored nonlinear low monomials.
    ar = tuple(addr)
    n = len(ar)
    assert 4 + n - 4 + len(outputs) <= 10
    anf = table.copy()
    for i in range(n):
        for j in range(1 << n):
            if (j >> i) & 1:
                anf[j] ^= anf[j ^ (1 << i)]
    small = [None, ar[0], ar[1], 26, ar[2], 27, 28, 29]
    g.ccx(ar[0], ar[1], 26)
    g.ccx(ar[0], ar[2], 27)
    g.ccx(ar[1], ar[2], 28)
    g.ccx(26, ar[2], 29)

    def visit(head, nxt, mask, fresh):
        for k, dst in enumerate(outputs):
            w = [small[z] for z in range(8) if anf[(mask << 3) + z] & (1 << k)]
            if not w:
                continue
            if head is None:
                for q in w:
                    if q is None:
                        g.x(dst)
                    else:
                        g.cx(q, dst)
            elif w == [None]:
                g.cx(head, dst)
            else:
                t = w[-1]
                for q in w[:-1]:
                    if q is None:
                        g.x(t)
                    else:
                        g.cx(q, t)
                g.ccx(t, head, dst)
                for q in reversed(w[:-1]):
                    if q is None:
                        g.x(t)
                    else:
                        g.cx(q, t)
        for i in range(nxt, n):
            nxtmask = mask | (1 << (i - 3))
            if head is None:
                visit(ar[i], i + 1, nxtmask, fresh)
            else:
                g.ccx(head, ar[i], fresh)
                visit(fresh, i + 1, nxtmask, fresh + 1)
                release(head, ar[i], fresh)

    visit(None, 3, 0, 30)
    release(26, ar[2], 29)
    release(ar[1], ar[2], 28)
    release(ar[0], ar[2], 27)
    release(ar[0], ar[1], 26)


def shift(g, arr, controls):
    # Left rotate data into an all-zero upper tail.
    n = len(arr)
    for b, q in enumerate(controls):
        d = 1 << b
        for start in range(math.gcd(n, d)):
            i = (start + d) % n
            while i != start:
                g.cswap(q, arr[start], arr[i])
                i = (i + d) % n


def zz(g, a, b, t, exp, sign=1):
    g.ccx(a, b, t)
    g.z(t, Fraction(sign, 1 << exp))
    g.erase(a, b, t)


def constant(g, out, places):
    # Shift the whole constant slice with low two bits of s.
    idx = places[0]
    vec = list(out) + [26, 27, 28]
    m = g.mark()
    shift(g, vec, [22, 23])
    stop = g.mark()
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
    g.undo(m, stop)
