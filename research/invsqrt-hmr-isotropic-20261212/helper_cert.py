"""Four-AND local lower bound. Run python helper_cert.py small.kmb. See HELPER.md.
Original circuit builder Syed Asad Ali, see NOTICE and LICENSE.txt.
"""
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys

from kmb import read


PANEL = [
    649483, 542926, 2998797, 1285920, 461071, 2625581, 1137551, 415374,
    618741, 931882, 2237975, 1644191, 270458, 1991916, 1463158, 434243,
    181146, 90553, 1904, 64828, 18798, 197921, 86079, 1899, 55470, 18642,
    7973, 4383, 1059, 7929, 4365, 1057, 156949, 82376, 1826, 29433, 16513,
    163178, 69990, 1821, 29128, 16384, 7320, 4113, 1027, 7282, 4096, 1024,
    673, 341, 9, 137, 74, 656, 335, 10, 136, 73, 32, 18, 6, 31, 20,
    465, 261, 8, 115, 65, 456, 256, 114, 64, 29, 17, 30, 16, 4, 3, 2, 1,
]
ONE = (1 << len(PANEL)) - 1
PIN = '117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613'


def extract(path):
    # One physically possible prefix tape suffices for a fixed boundary model.
    data = Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest() == PIN
    _, _, rows = read(data)
    q = [sum(((x >> j) & 1) << i for i, x in enumerate(PANEL))
         for j in range(22)] + [0] * 14
    stack, bits, angles = [True], defaultdict(bool), []
    for i, (op, w, m, guard, angle) in enumerate(rows[:8239]):
        if i == 8126:
            assert rows[i][:4] == (80, (15,), 1718, None)
            values = [q[j] for j in (14, 28, 7, 26, 13, 17, 1, 18, 15)]
        active = stack[-1]
        if guard is not None:
            active &= bits[guard & 0x7fffffff] ^ bool(guard >> 31)
        gate = op & 127
        if gate == 1:
            if guard is not None:
                stack.append(active)
            else:
                stack.pop()
        elif not active:
            continue
        elif gate == 80:
            q[w[0]] = 0
            bits[m] = False
        elif gate in (64, 65, 66):
            bits[m] = not bits[m] if gate == 66 else gate == 65
        elif gate in (17, 33, 49):
            change = ONE
            for j in w[:-1]:
                change &= q[j]
            q[w[-1]] ^= change
        elif gate in (34, 50):
            j, k = w[-2:]
            change = (q[j] ^ q[k]) & (q[w[0]] if gate == 50 else ONE)
            q[j] ^= change
            q[k] ^= change
        elif gate == 19 and i >= 8126:
            angles.append((i, q[w[0]], int.from_bytes(angle, 'little')))
        else:
            assert gate in (0, 16, 19, 32, 48)
    assert len(stack) == 1 and q[15] == q[18] == 0
    assert [i for i, _, _ in angles] == [8132, 8152, 8176, 8203]
    assert angles[0][2] == angles[2][2] == 7 << 125
    assert len({tuple((x >> j) & 1 for x in values)
                for j in range(len(PANEL))}) == len(PANEL)
    return values, [x for _, x, _ in angles]


def reduce_vector(x, echelon):
    for y in echelon:
        x = min(x, x ^ y)
    return x


def basis(vectors):
    out = []
    for x in vectors:
        z = reduce_vector(x, out)
        if z:
            out.append(z)
    return tuple(out)


def span(vectors):
    out = [0]
    for x in vectors:
        out += [x ^ z for z in out]
    return out


def square(vectors):
    return [x & y for i, x in enumerate(vectors) for y in vectors[i:]]


def frames(state):
    # First coordinate retained and available to controls, second is updated.
    # Intervening discards are allowed for free in the data-only search.
    yield 0, 0
    for k in span(state)[1:]:
        yield k, 0
        yield 0, k
        if len(state) == 2:
            yield k, next(x for x in state if x != k)


def certify(path):
    values, angles = extract(path)
    a, b, c, e, u, v, t, d, w = values
    assert w == (u & (ONE ^ v))
    assert d == ONE ^ v ^ (w & (ONE ^ t))
    g = a & (c ^ e)
    U = g ^ ((a ^ c ^ d) & (b ^ c ^ d)) ^ c
    Q = d ^ U
    J = a & (b ^ c ^ Q)
    V = Q ^ J ^ (b & (a ^ c ^ J))
    T = ONE ^ g ^ J
    assert angles == [g ^ c ^ e, ONE ^ U, ONE ^ J ^ c ^ e, ONE ^ V]
    assert not (angles[0] & angles[2]) and T == (angles[0] ^ angles[2])

    E = [ONE, a, b, c, e, u, v, t]
    B = basis(E)
    H = basis(E + [d, w])
    G = basis(E + [d, w, U, V, T])
    assert (len(B), len(H), len(G)) == (8, 10, 13)
    norm = lambda x: reduce_vector(x, B)
    project = lambda x: reduce_vector(x, G)
    targets = list(map(norm, [U, V, T]))
    linear = span(E[1:])
    fixed, mixed = defaultdict(list), defaultdict(list)
    for i, x in enumerate(linear[1:], 1):
        for j, y in enumerate(linear):
            if j >= (i ^ j):
                continue
            p = x & y
            mixed[i, project(p)].append(p)
            if i < j:
                fixed[project(p)].append(p)

    @lru_cache(None)
    def products(k, h):
        # Products modulo E and k. Once the outside direction h is chosen
        # only projected values 0 and h are allowed for every further gate.
        if h is None:
            result = [p for group in fixed.values() for p in group]
            if k:
                result += [x & (k ^ y) for i, x in enumerate(linear[1:], 1)
                           for j, y in enumerate(linear) if j < (i ^ j)]
        else:
            result = fixed[0] + fixed.get(h, [])
            if k:
                projections = span([project(k & x) for x in E[1:]])
                for i, x in enumerate(linear[1:], 1):
                    r = projections[i]
                    for z in (r, r ^ h):
                        for p in mixed.get((i, z), ()):
                            result.append((k & x) ^ p)
        return result

    initial = (norm(d), norm(w))
    for k in span(initial):
        for p in products(k, None):
            assert project(p) or not reduce_vector(p, H)

    counts = [0] * 5
    paths = []

    def visit(state, history, flags, h, trail):
        depth = len(trail)
        counts[depth] += 1
        if depth == 4:
            if (flags & 3) == 3:
                paths.append((flags, trail))
            return
        for k, y in frames(state):
            for p in products(k, h):
                residual = reduce_vector(p, history)
                if not residual:
                    continue
                outside = project(p)
                assert (h is None and outside) or outside in (0, h)
                new = (norm(y ^ p),) if not k else (k, norm(y ^ p))
                avail = span(new)
                marked = flags
                for i, target in enumerate(targets):
                    if target in avail:
                        marked |= 1 << i
                visit(new, history + (residual,), marked, h or outside,
                      trail + [(k, y, new)])

    visit(initial, H, 0, None, [])
    assert paths
    finals = set()
    for flags, trail in paths:
        assert flags == 3  # U,V exposed, never the single T predicate.
        assert trail[0][:2] == (norm(d), 0)
        assert set(span(trail[1][2])) == set(span([norm(U), norm(d)]))
        assert trail[2][:2] == (norm(Q), 0)
        assert trail[3][0] and trail[3][1]
        for p in (J, J ^ (a & b)):
            if (set(span(trail[2][2])) == set(span([norm(Q), norm(p)]))
                    and set(span(trail[3][2])) == set(span([norm(p), norm(V)]))):
                finals.add(p)
                break
        else:
            raise AssertionError('unclassified endpoint')
    assert finals == {J, J ^ (a & b)}

    # Conditional Z/CZ plus the original late sign direction J are free.
    # For the first test, even granting both possible post-erasure trails
    # simultaneously cannot express d. For the second, test each last line.
    after_d = [J]
    for p in finals:
        after_d += square(E + [Q, p]) + square(E + [p, V])
    assert reduce_vector(d, basis(after_d))
    last = basis(square(E) + [J, d])
    for p in finals:
        for k in (p, V, p ^ V):
            other = V if k == p else p
            assert (reduce_vector(k, last) or
                    reduce_vector(other, basis(square(E + [k]) + [J, d])))
    return dict(parent=PIN, witnesses=len(PANEL), ranks=[len(B), len(H), len(G)],
                paths_by_depth=counts, exposing_U_V=len(paths), exposing_U_V_T=0,
                final_spaces=len(finals), d_obstruction=True,
                final_obstructions=3 * len(finals))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print(json.dumps(certify(sys.argv[1] if len(sys.argv) > 1 else 'small.kmb'),
                     indent=2))
