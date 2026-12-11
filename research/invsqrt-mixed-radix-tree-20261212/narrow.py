"""Output-free carry schedule for a complete 34Q oracle."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from oracle import Gates
from selectors_inv import A, zz

from faster import load as base_load
from short import constant

SCHEDULE = None
RAD = "2222223333333"
SKIP = "LKJIHGFECBAAA"
EDGE = (0, 2, 3, 3)
DROP = 3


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


def load(g, addr, targets, table, parked=False):
    # parked keeps D shifted by the low exponent bit in q0..14,q26.
    # Rebase the selector's nominal q26..35 workspace on the free wires.
    small = len(addr) + len(targets) <= 9
    if small and not parked:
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
                if parked:
                    assert small
                    return q - 2 + int(q >= 28)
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


def chain(g, v, terms, e, active):
    # a contains the parity of the processed inputs. Each pair contributes
    # one carry. Coefficients weight the carry directly in phase.
    a, b, c, t, aux = 29, 30, 31, 24, 25

    def product(pair, q, release=False):
        i, j = pair
        if i == j:
            g.cx(v[i], q)
        else:
            (g.erase if release else g.ccx)(v[i], v[j], q)

    product(terms[0], a)
    for idx in range(1, len(terms), 2):
        product(terms[idx], b)
        product(terms[idx + 1], c)
        g.cx(a, b)
        g.cx(a, c)
        g.ccx(b, c, t)
        g.cx(a, t)
        for mask, shift in active:
            zz(g, t, mask, aux, e + shift - 1)
        g.cx(a, t)
        g.erase(b, c, t)
        g.cx(a, c)
        g.cx(a, b)
        g.cx(b, a)
        g.cx(c, a)
        product(terms[idx], b, True)
        product(terms[idx + 1], c, True)
    for mask, shift in active:
        zz(g, a, mask, aux, e + shift)
    # Remove linear pieces with Clifford operations. A single HMR on
    # the remaining XOR needs one CZ per monomial on its shared coin.
    for i, j in terms:
        if i == j:
            g.cx(v[i], a)
    g.rows.append(f"HMR q{a} b{g.bit}")
    for i, j in terms:
        if i != j:
            g.rows.append(f"CZ q{v[i]} q{v[j]} if b{g.bit}")
    g.bit += 1


def triple(g, v, terms, e, active, floor):
    if len(terms) > 3:
        return chain(g, v, terms, e, active)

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
        # Only chain terms having no nonzero dropped parity. For a
        # chain, find a set of carry positions avoiding the three stashes.
        if (
            len(terms) >= 5
            and len(terms) % 6 in (1, 2, 5)
            and all(
                e + b + 2 * max(0, j - 14) < floor for _, j in terms for _, b in active
            )
        ):
            n = len(terms) - (len(terms) % 2 == 0)
            for selection in combinations(terms, n):
                blocked = {x for pair in selection for x in pair}
                if (
                    len(blocked & set(range(5))) <= 3
                    and len(blocked & set(range(10))) <= 7
                ):
                    groups.append((selection, e, active))
                    terms = [pair for pair in terms if pair not in selection]
                    break
            else:
                if len(terms) == 8:
                    for selection in combinations(terms, 5):
                        blocked = {x for pair in selection for x in pair}
                        if (
                            len(blocked & set(range(5))) <= 3
                            and len(blocked & set(range(10))) <= 7
                        ):
                            groups.append((selection, e, active))
                            terms = [pair for pair in terms if pair not in selection]
                            break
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


def linear(g, outputs, positions):
    v, history = move(g, 1)
    # Only one of the four residue classes needs the extra high slot.
    terms = {
        (q, i): w
        for q, (w, skip) in zip(outputs, positions)
        for i in range(skip, 22)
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
        for (q, i), w in terms.items():
            if i % 4 != lane:
                continue
            d = v[i] if i < 18 else 29
            g.ccx(q, d, 30)
            g.z(30, Fraction(-w, 1 << (49 - i)))
            g.erase(q, d, 30)
        restore_move(g, extra)
    restore_move(g, history)


def lane_move(g, ctl, a, b, clean, h):
    if clean:
        g.ccx(ctl, a, b)
        g.cx(b, a)
    else:
        g.cswap(ctl, a, b)
    h.append((ctl, a, b, clean))


def first_shift(g, history, release):
    if release:
        restore_move(g, history)
    else:
        for i in range(14, 1, -1):
            lane_move(g, 22, i, 26 if i == 14 else i + 1, i == 14, history)


def ternary(g, w, skip):
    """The two masks of a trit are exclusive. One HMR pays both CZs."""
    x = list(range(15)) + [26, 27, 28]
    base = []
    for i in range(15, 3, -1):
        lane_move(g, 23, x[i], x[i + 2], i >= 14, base)

    def push(lane, tmp):
        h = []
        for i in reversed(range(8 + lane, 18, 4)):
            lane_move(g, 24, x[i], tmp if i >= 14 else x[i + 4], i >= 14, h)
        return h

    prev, cur = 29, 30
    h = push(2, prev)
    for lane in (3, 0, 1, 2):
        nxt = push(lane, cur)
        for i in range(lane, 23, 4):
            if i < skip:
                continue
            pairs = []
            if i < 22:
                pairs.append((32, x[i] if i < 18 else cur))
            if i > 0:
                pairs.append((33, x[i - 1] if i - 1 < 18 else prev))
            for a, b in pairs:
                g.ccx(a, b, 31)
            g.z(31, Fraction(-w, 1 << (49 - i)))
            g.rows.append(f"HMR q31 b{g.bit}")
            for a, b in pairs:
                g.rows.append(f"CZ q{a} q{b} if b{g.bit}")
            g.bit += 1
        restore_move(g, h)
        prev, cur, h = cur, prev, nxt
    restore_move(g, h)
    restore_move(g, base)


def emit(g, rows, bits, cuts, floor):
    # Move directly between successive slices, including across polynomials.
    # old describes the live 3-bit word in q31,32,33. A trit uses q32,33 only.
    assert (tuple(bits), tuple(cuts), floor) == ((30, 18, 10), (38, 40), 40)
    old = [0] * 128

    def step(values, width, parked=False):
        nonlocal old
        addr = A + ((22,) if len(values) == 256 else ())
        if len(values) == 2 * len(old):
            old *= 2
        assert len(old) == len(values)
        new = [v << (3 - width) for v in values]
        n = 3 if width == 3 or any(y & 1 for y in old) else 2
        load(
            g,
            addr,
            list(range(34 - n, 34)),
            [(p ^ q) >> (3 - n) for p, q in zip(old, new)],
            parked,
        )
        old = new

    for start in range(0, 30, 3):
        step([(r[0] >> start) & 7 for r in rows], 3)
        constant(g, [31, 32, 33], [30 - start - i for i in range(3)])
    # A position's weight is the product of *all* preceding radices.
    # The register scheduling is free to gather non-adjacent binary digits.
    positions = {2: [], 3: []}
    weight = 1
    assert len(RAD) == len(SKIP)
    for ch, omit in zip(RAD, SKIP):
        positions[int(ch)].append((weight, ord(omit) - 65))
        weight *= int(ch)
    assert all(0 <= r[1] < weight for r in rows)
    assert len(positions[2]) % 3 == 0
    for start in range(0, len(positions[2]), 3):
        batch = positions[2][start:start + 3]
        step([sum(((r[1] // w) % 2) << i for i, (w, _) in enumerate(batch))
              for r in rows], 3)
        linear(g, [31, 32, 33], batch)
    history = []
    if SCHEDULE is not None:
        assert sorted(SCHEDULE) == list(range(len(positions[3])))
        positions[3] = [positions[3][j] for j in SCHEDULE]
    for k, (w, skip) in enumerate(positions[3]):
        step([(r[1] // w) % 3 for r in rows], 2, k > 0)
        if k == 0:
            first_shift(g, history, False)
        ternary(g, w, skip)
    first_shift(g, history, True)
    for start in range(0, 10, 2):
        step([(r[i] >> start) & 3 for i in (2, 3) for r in rows], 2)
        square(g, [32, 33], [10 - start, 9 - start], cuts[1], floor)
    step([0] * 256, 2)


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
