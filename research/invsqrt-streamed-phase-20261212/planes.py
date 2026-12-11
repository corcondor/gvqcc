"""Low-width phase synthesis. Coefficients are streamed as short bit planes.
No product, slope result or final phase word is ever allocated.
"""

import math
from fractions import Fraction

from initial import constant, load
from selectors_inv import shift, zz


def clear(g, addr, out, table):
    """Measure the coefficient slice, pay its GF(2) dual on two monomial bases."""
    coins = []
    for q in out:
        coins.append(g.bit)
        g.rows.append(f"HMR q{q} b{g.bit}")
        g.bit += 1
    a = table.copy()
    for i in range(len(addr)):
        for j in range(len(a)):
            if j & (1 << i):
                a[j] ^= a[j ^ (1 << i)]

    def basis(x, y, z, t):
        g.ccx(x, y, t)
        g.ccx(x, z, t + 1)
        g.ccx(y, z, t + 2)
        g.ccx(t, z, t + 3)
        return [None, x, y, t, z, t + 1, t + 2, t + 3]

    def release(x, y, z, t):
        g.erase(t, z, t + 3)
        g.erase(y, z, t + 2)
        g.erase(x, z, t + 1)
        g.erase(x, y, t)

    lo = basis(*addr[:3], 26)
    hi = basis(*addr[3:6], 30)
    for j in range(len(a) // 8):
        v = hi[j & 7]
        pair = j >= 8 and v is not None
        if pair:
            g.ccx(v, addr[6], 34)
        head = (34 if pair else addr[6]) if j >= 8 else v
        for k, coin in enumerate(coins):
            ws = [lo[b] for b in range(8) if (a[8 * j + b] >> k) & 1]
            for u in ws:
                z = [q for q in (head, u) if q is not None]
                gate = ("NEG", "Z", "CZ")[len(z)]
                g.rows.append(gate + "".join(f" q{q}" for q in z) + f" if b{coin}")
        if pair:
            g.erase(v, addr[6], 34)
    release(*addr[3:6], 30)
    release(*addr[:3], 26)


def coeff(idx, B, degree, r, bits):
    """Taylor at the midpoint, translated to the left edge (powers of unsigned d)."""
    p, j = divmod(idx, B)
    h = 0.5 / B
    c = 1 + (j + 0.5) / B
    a = 1 / math.sqrt((1 << p) * c)
    t = [a, -a / (2 * c), 3 * a / (8 * c * c), -5 * a / (16 * c**3)]
    if degree == 2:
        t[1] -= 15 * a * h * h / (64 * c**3)
    v = sum(math.comb(i, r) * t[i] * (-h) ** (i - r) for i in range(r, degree + 1))
    return round(abs(v) * (1 << bits))


def powers(g, out, places, w, degree, cut):
    # s = r*u+v (r is the current power), so 2^s D^r = 2^v (D << u)^r.
    # For s>=8 there are at most five mantissa bits and D is zero.
    r = degree
    tmp = list(range(26, 36 - len(out)))
    u = {1: [22, 23, 24], 2: [23, 24], 3: [24]}[r]
    n = (1 << len(u)) - 1
    d = list(range(w)) + tmp[:n]
    m = g.mark()
    shift(g, d, u)
    c = list(out)
    if r == 2:
        c += tmp[n : n + 1]
        shift(g, c, [22])
    if r == 3:
        c += tmp[n : n + 4]
        shift(g, c, [22, 23])
        shift(g, c, [24])
    work = tmp[n + len(c) - len(out) :]
    assert len(work) >= r
    end = g.mark()
    # Enumerate distinct monomials after b^j=b and combine all permutations.
    for i in range(len(d)):
        if r == 1:
            for l, q in enumerate(c):
                exp = 31 + places[0] - l - i
                if exp <= cut - max(i - w + 1, 0):
                    zz(g, q, d[i], work[0], exp, -1)
            continue
        for j in range(i, len(d)):
            if r == 2:
                min_s = 2 * max(0, j - w + 1)
                if i < 2 * min_s + min_s // 2:
                    continue
                b = 52 + places[0] - i - j - int(i != j)
                active = [(q, b - l) for l, q in enumerate(c) if b - l <= cut - min_s]
                if not active:
                    continue
                v = d[i]
                if i != j:
                    g.ccx(d[i], d[j], work[0])
                    v = work[0]
                for q, exp in active:
                    zz(g, q, v, work[1], exp)
                if i != j:
                    g.erase(d[i], d[j], v)
            else:
                for k in range(j, len(d)):
                    min_s = 4 * max(0, k - w + 1)
                    if i < 2 * min_s + min_s // 4:
                        continue
                    mult = 1 if i == k else 3 if i == j or j == k else 6
                    b = 73 + places[0] - i - j - k
                    active = [
                        (q, b - l)
                        for l, q in enumerate(c)
                        if b - l <= cut - min_s + int(math.log2(mult))
                    ]
                    if not active:
                        continue
                    v = d[i]
                    factors = []
                    for h in sorted({j, k} - {i}):
                        t = work[len(factors)]
                        g.ccx(v, d[h], t)
                        factors.append((v, d[h], t))
                        v = t
                    for q, exp in active:
                        g.ccx(q, v, work[2])
                        g.z(work[2], Fraction(-mult, 1 << exp))
                        g.erase(q, v, work[2])
                    for z in reversed(factors):
                        g.erase(*z)
    g.undo(m, end)


def compile_phase(g, bits, cuts):
    degree = len(bits) - 1
    w = 15 if degree == 2 else 16
    B = 1 << (21 - w)
    addr = list(range(w, 22))
    for r, b in enumerate(bits):
        stripe = min(10 - len(addr), [4, 2, 4, 2][r])
        a = [coeff(j, B, degree, r, b) for j in range(2 * B)]
        for start in range(0, max(a).bit_length(), stripe):
            count = min(stripe, max(a).bit_length() - start)
            table = [(v >> start) & ((1 << count) - 1) for v in a]
            outs = list(range(36 - count, 36))
            places = [b - start - i for i in range(count)]
            load(g, addr, outs, table)
            if r == 0:
                constant(g, outs, places)
            else:
                powers(g, outs, places, w, r, cuts[r - 1])
            clear(g, addr, outs, table)


def emit(g):
    compile_phase(g, (29, 23, 17), (42, 42))
