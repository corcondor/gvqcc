"""Output-free carry schedule for a complete 34Q oracle."""

import json

EDGE = (0, 2, 3, 3)
DROP = 3
from collections import defaultdict
from pathlib import Path

from oracle import Gates
from selectors_inv import A, zz

from faster import load as base_load
from short import constant


def flag(g, i, release):
    # Recycle uncomputed lower exponent bits during the 16-way AND.
    src = list(range(22 - (2 << i), 22))
    f = 22 + i
    work = list(range(22, f)) + list(range(26, 34))
    for q in src:
        g.x(q)
    if i == 3:
        early = [(src[0], src[1], work[0])] + [
            (work[k - 1], src[k + 1], work[k]) for k in range(1, 4)
        ]
        for term in early:
            g.ccx(*term)
        for term in reversed(early[:-1]):
            g.erase(*term)
        chain = [work[3]] + src[5:]
        work.remove(work[3])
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
        for term in early[:-1]:
            g.ccx(*term)
        for term in reversed(early):
            g.erase(*term)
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
    v = list(range(15)) + list(range(26, 29))
    size = 15
    history = []
    for b, ctl in enumerate([22, 23] if r == 1 else [23, 24]):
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


def pack(g, spots=(0, 1, 2)):
    # Store u=s>>1 on conditionally clean low residual wires. u>=1 implies
    # four low zeros. Only u>=2 needs the original parity at the first spot.
    m = g.mark()
    for i, q in enumerate(spots):
        g.cx(23 + i, q)
    g.cx(25, 24)
    g.cx(24, 23)
    g.ccx(24, spots[0], 23)
    g.cx(25, 24)
    g.ccx(23, spots[1], 24)
    g.ccx(23, spots[2], 25)
    return m, g.mark()


def load(g, addr, targets, table):
    # Rebase the selector's nominal q26..35 workspace on the free wires.
    small = len(addr) + len(targets) <= 9
    if small:
        m = g.mark()
        g.cx(25, 0)
        g.cx(25, 24)
        g.ccx(24, 0, 25)
        undo = m, g.mark()
    else:
        undo = pack(g)

    class View:
        def __getattr__(self, name):
            def translate(q):
                if q < 26:
                    return q
                if q >= 36 - len(targets):
                    return q - 2
                return q - 2 + int(small)

            return lambda *args: getattr(g, name)(*map(translate, args))

    base_load(View(), addr, [q + 2 for q in targets], table, paid_weight=10000)
    g.undo(*undo)


def schedule(g, v, groups, floor):
    # After shifting by u, D<<u has 5u trailing zeros. Choose three
    # stashes not read in the batch. Only the parity stash may be >=5.
    while groups:

        def covers(triple):
            return [
                k
                for k, (pairs, _, _) in enumerate(groups)
                if not any(i in triple or j in triple for i, j in pairs)
            ]

        choices = (
            (z, a, b)
            for z in range(10)
            for a in range(5)
            for b in range(a + 1, 5)
            if z not in (a, b)
        )
        stash = max(choices, key=lambda t: len(covers(t)))
        use = covers(stash)
        assert use
        undo = pack(g, stash)
        for k in reversed(use):
            pairs, e, active = groups.pop(k)
            triple(g, v, pairs, e, active, floor)
        g.undo(*undo)


def triple(g, v, terms, e, active, floor):
    # a+b+c = parity + 2*majority. The nonlinear part of the majority
    # is one fresh AND. Restore its operands before each local erasure.
    a, b, c, t, aux = 29, 30, 31, 24, 25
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
                (q, b)
                for q, b in zip(outputs, places)
                if e + b
                <= cut
                - smin
                - EDGE[smin // 2]
                - (smin == 0 and ((DROP >> (b - 1)) & 1))
            )
            if terms:
                buckets[e, terms].append((i, j))
    remaining = defaultdict(list)
    groups = []
    for (e, active), terms in buckets.items():
        while len(terms) >= 3:
            groups.append((terms[:3], e, active))
            terms = terms[3:]
        for i, j in terms:
            for q, b in active:
                remaining[i, q].append((j, e + b))
    schedule(g, v, groups, floor)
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
    # Only one of the four residue classes needs the extra high slot.
    terms = {
        (q, i): b + 31 - i
        for q, b in zip(outputs, places)
        for i in range(22)
        if b + 31 - i <= cut - max(i - 14, 0)
    }
    for lane in range(4):
        extra = []
        for i in reversed(range(8 + lane, 18, 4)):
            a, d = v[i], v[i + 4] if i + 4 < 18 else 29
            clean = i + 4 >= 18
            extra.append((24, a, d, clean))
            if clean:
                g.ccx(24, a, d)
                g.cx(d, a)
            else:
                g.cswap(24, a, d)
        for (q, i), e in terms.items():
            if i % 4 != lane:
                continue
            d = v[i] if i < 18 else 29
            zz(g, q, d, 31, e, -1)
        restore_move(g, extra)
    restore_move(g, history)


def emit(g, rows, bits, cuts, floor):
    for r, width in enumerate((3, 2, 2)):
        addr = A + ((22,) if r == 2 else ())
        coeff = [rows[i & 127][r + (i >> 7)] for i in range(1 << len(addr))]
        old = [0] * len(coeff)
        targets = list(range(34 - width, 34))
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
