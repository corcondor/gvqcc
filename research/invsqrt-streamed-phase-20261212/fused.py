"""Fold equal-weight partial products in triples and update one live selector slice."""

from collections import defaultdict

from selectors_inv import A, coefficients, constant, load, zz


def move(g, r):
    # Low to high. If bit b is set then D contains >= 2*r*2**b trailing zeros.
    v = list(range(15)) + list(range(26, 33 if r == 1 else 29))
    size = 15
    for b, control in enumerate([22, 23, 24] if r == 1 else [23, 24]):
        step = 1 << b
        for i in range(size - 1, 2 * r * step - 1, -1):
            g.cswap(control, v[i], v[i + step])
        size += step
    return v


def triple(g, v, terms, e, active):
    # a+b+c = parity + 2*majority. The nonlinear part of the majority
    # is one fresh AND. Restore its operands before each local erasure.
    a, b, c, t, aux = range(29, 34)
    for (i, j), q in zip(terms, (a, b, c)):
        if i == j:
            g.cx(v[i], q)
        else:
            g.ccx(v[i], v[j], q)
    g.cx(a, b)
    g.cx(a, c)
    g.ccx(b, c, t)
    g.cx(a, t)
    g.cx(b, a)
    g.cx(c, a)
    for mask, shift in active:
        zz(g, a, mask, aux, e + shift)
        zz(g, t, mask, aux, e + shift - 1)
    g.cx(c, a)
    g.cx(b, a)
    g.cx(a, t)
    g.erase(b, c, t)
    g.cx(a, c)
    g.cx(a, b)
    for (i, j), q in zip(terms, (a, b, c)):
        if i == j:
            g.cx(v[i], q)
        else:
            g.erase(v[i], v[j], q)


def square(g, outputs, places, cut):
    m = g.mark()
    v = move(g, 2)
    end = g.mark()
    buckets = defaultdict(list)
    for i in range(len(v)):
        for j in range(i, len(v)):
            smin = 2 * max(0, j - 14)
            if i < 5 * (smin // 2):
                continue
            e = 52 - i - j - int(i != j)
            terms = tuple(
                (q, b) for q, b in zip(outputs, places) if e + b <= cut - smin
            )
            if terms:
                buckets[e, terms].append((i, j))
    remaining = defaultdict(list)
    for (e, active), terms in buckets.items():
        while len(terms) >= 3:
            triple(g, v, terms[:3], e, active)
            terms = terms[3:]
        for i, j in terms:
            for q, b in active:
                remaining[i, q].append((j, e + b))
    for (i, q), row in remaining.items():
        g.ccx(v[i], q, 29)
        for j, b in row:
            if i == j:
                g.z(29, 2.0 ** (-b))
            else:
                zz(g, 29, v[j], 30, b)
        g.erase(v[i], q, 29)
    g.undo(m, end)


def linear(g, outputs, places, cut):
    m = g.mark()
    v = move(g, 1)
    end = g.mark()
    for q, b in zip(outputs, places):
        for i, d in enumerate(v):
            e = b + 31 - i
            if e <= cut - max(i - 14, 0):
                zz(g, q, d, 33, e, -1)
    g.undo(m, end)


def emit(g, bits=(27, 19, 13), cuts=(39, 41)):
    for r, width in enumerate((3, 2, 2)):
        addr = A + ((22,) if r == 2 else ())
        coeff = [coefficients(i, r, bits[r]) for i in range(1 << len(addr))]
        old = [0] * len(coeff)
        targets = list(range(36 - width, 36))
        top = max(coeff).bit_length()
        for start in range(0, top, width):
            count = min(width, top - start)
            values = [(x >> start) & ((1 << count) - 1) for x in coeff]
            load(g, addr, targets, [a ^ b for a, b in zip(old, values)])
            places = [bits[r] - start - i for i in range(count)]
            if r == 0:
                constant(g, targets[:count], places)
            else:
                (linear if r == 1 else square)(g, targets[:count], places, cuts[r - 1])
            old = values
        load(g, addr, targets, old)
