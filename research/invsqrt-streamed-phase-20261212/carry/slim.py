"""Output-free carry schedule for a complete 36Q oracle."""

import json
from collections import defaultdict
from pathlib import Path

from oracle import Gates
from selectors_inv import A, zz

from better_load import load
from fast_constant import constant


def flag(g, i, release):
    # Recycle uncomputed lower exponent bits during the 16-way AND.
    src = list(range(22 - (2 << i), 22))
    f = 22 + i
    work = list(range(22, f)) + list(range(26, 36))
    for q in src:
        g.x(q)
    if i == 3:
        u, v = work[:2]
        g.ccx(src[0], src[1], u)
        g.ccx(u, src[2], v)
        g.erase(src[0], src[1], u)
        chain = [v] + src[3:]
        work.remove(v)
    else:
        chain = src
    prev = chain[0]
    history = []
    for k, q in enumerate(chain[1:-1]):
        g.ccx(prev, q, work[k])
        history.append((prev, q, work[k]))
        prev = work[k]
    (g.erase if release else g.ccx)(prev, chain[-1], f)
    for triple in reversed(history):
        g.erase(*triple)
    if i == 3:
        g.ccx(src[0], src[1], u)
        g.erase(u, src[2], v)
        g.erase(src[0], src[1], u)
    for q in src:
        g.x(q)


def normalize(g, restore=False):
    def even():
        g.x(21)
        if restore:
            g.cx(21, 0)
        for i in range(1, 21) if restore else range(20, 0, -1):
            g.cswap(21, i, i - 1)
        if not restore:
            g.cx(21, 0)
        g.x(21)

    if restore:
        even()
    for i in range(4) if restore else range(3, -1, -1):
        h = 2 << i
        if not restore:
            flag(g, i, False)
        for k in range(22 - h) if restore else range(21 - h, -1, -1):
            g.cswap(22 + i, k, k + h)
        if restore:
            flag(g, i, True)
    if not restore:
        even()


def move(g, r):
    v = list(range(15)) + list(range(26, 33 if r == 1 else 29))
    size = 15
    history = []
    for b, ctl in enumerate([22, 23, 24] if r == 1 else [23, 24]):
        h = 1 << b
        for i in range(size - 1, 2 * r * h - 1, -1):
            a, d = v[i], v[i + h]
            clean = i + h >= size
            history.append((ctl, a, d, clean))
            if clean:
                g.ccx(ctl, a, d)
                g.cx(d, a)
            else:
                g.cswap(ctl, a, d)
        size += h
    return v, history


def restore_move(g, history):
    for ctl, a, d, clean in reversed(history):
        if clean:
            g.cx(d, a)
            g.erase(ctl, a, d)
        else:
            g.cswap(ctl, a, d)


def triple(g, v, terms, e, active, floor):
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
    # Only the majority contributes to the output on the lowest columns.
    min_s = 2 * max(0, min(j for _, j in terms) - 14)
    keep = [(q, b) for q, b in active if e + b + min_s < floor]
    if keep:
        g.cx(b, a)
        g.cx(c, a)
        for mask, shift in keep:
            zz(g, a, mask, aux, e + shift)
        g.cx(c, a)
        g.cx(b, a)
    for mask, shift in active:
        zz(g, t, mask, aux, e + shift - 1)
    g.cx(a, t)
    g.erase(b, c, t)
    g.cx(a, c)
    g.cx(a, b)
    for (i, j), q in zip(terms, (a, b, c)):
        if i == j:
            g.cx(v[i], q)
        else:
            g.erase(v[i], v[j], q)


def square(g, outputs, places, cut, floor):
    v, history = move(g, 2)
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
            triple(g, v, terms[:3], e, active, floor)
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
    restore_move(g, history)


def linear(g, outputs, places, cut):
    v, history = move(g, 1)
    for q, b in zip(outputs, places):
        for i, d in enumerate(v):
            e = b + 31 - i
            if e <= cut - max(i - 14, 0):
                zz(g, q, d, 33, e, -1)
    restore_move(g, history)


def emit(g, rows, bits, cuts, floor):
    for r, width in enumerate((3, 2, 2)):
        addr = A + ((22,) if r == 2 else ())
        coeff = [rows[i & 127][r + (i >> 7)] for i in range(1 << len(addr))]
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
            elif r == 1:
                linear(g, targets[:count], places, cuts[0])
            else:
                square(g, targets[:count], places, cuts[1], floor)
            old = values
        load(g, addr, targets, old)


def build(params, table, dest):
    import hashlib
    from collections import Counter

    import kickmix as km

    g = Gates()
    normalize(g)
    emit(g, json.loads(Path(table).read_text()), params[:3], params[3:5], params[5])
    normalize(g, True)
    circuit = km.Circuit("\n".join(g.rows) + "\n")
    circuit.to_file(dest, format="kmb")
    h = Counter(row.split()[0] for row in g.rows)
    print(
        json.dumps(
            {
                "sha256": hashlib.sha256(Path(dest).read_bytes()).hexdigest(),
                "ops": len(circuit),
                "qubits": circuit.num_qubits,
                "paid": h["CCX"] + h["CSWAP"],
                "histogram": h,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    import sys

    build(tuple(map(int, sys.argv[1:7])), sys.argv[7], sys.argv[8])
