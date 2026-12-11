"""GF(4096) = GF(2)[t]/(t^12+t^6+t^4+t+1) and small polynomial helpers.

Own code (independent of any downloaded script). Public weights W_j are read
from the fieldChecks literal of the downloaded Paired.lean (text only).
Polynomials are lists, lowest degree first.
"""
import os
import re

MOD = 0x1053
Q = 4096


def _mul0(a, b):
    z = 0
    while b:
        if b & 1:
            z ^= a
        b >>= 1
        a <<= 1
        if a & Q:
            a ^= MOD
    return z


def _order(g):
    x, n = g, 1
    while x != 1:
        x = _mul0(x, g)
        n += 1
    return n


GEN = next(g for g in range(2, Q) if _order(g) == Q - 1)
EXP = [1] * (2 * (Q - 1))
for _i in range(1, Q - 1):
    EXP[_i] = _mul0(EXP[_i - 1], GEN)
for _i in range(Q - 1):
    EXP[_i + Q - 1] = EXP[_i]
LOG = [0] * Q
for _i in range(Q - 1):
    LOG[EXP[_i]] = _i


def mul(a, b):
    if a and b:
        return EXP[LOG[a] + LOG[b]]
    return 0


def inv(a):
    if not a:
        raise ZeroDivisionError("inv(0)")
    return EXP[Q - 1 - LOG[a]]


def div(a, b):
    return mul(a, inv(b))


def prod(xs):
    z = 1
    for x in xs:
        z = mul(z, x)
    return z


# ---------------- polynomials (low -> high) ----------------
def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return p


def padd(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] ^= x
    for i, x in enumerate(b):
        r[i] ^= x
    return r


def pmul(a, b):
    """schoolbook product; NOT counted (used only as an oracle / for public data)."""
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            lx = LOG[x]
            for j, y in enumerate(b):
                if y:
                    r[i + j] ^= EXP[lx + LOG[y]]
    return r


def peval(p, x):
    y = 0
    for c in reversed(p):
        y = mul(y, x) ^ c
    return y


def pdivmod(a, b):
    a = list(a)
    b = trim(b)
    if not b:
        raise ZeroDivisionError
    db = len(b) - 1
    ib = inv(b[-1])
    q = [0] * max(0, len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = mul(a[i], ib)
        if c:
            q[i - db] = c
            for j, y in enumerate(b):
                a[i - db + j] ^= mul(c, y)
    return q, a[:db]


def peq(a, b):
    return trim(a) == trim(b)


# ---------------- public weights ----------------
HERE = os.path.dirname(os.path.abspath(__file__))


def load_weights():
    """W[1..27] (index 0 unused), each [a, b, a] = a + b X + a X^2."""
    src = open(os.path.join(HERE, "Paired_remote.lean"), encoding="utf-8").read()
    line = re.search(r"def fieldChecks[^\n]*:=\s*\[([^\n]*)\]", src).group(1)
    triples = [tuple(map(int, t)) for t in re.findall(r"\((\d+),(\d+),(\d+)\)", line)]
    assert len(triples) == 27
    return [None] + [[a, b, a] for a, b, _ in triples]


W = load_weights()


def rank_gf(rows):
    """rank over GF(4096) of a list of row vectors (pure python, small sizes)."""
    piv = {}
    r = 0
    for row in rows:
        v = list(row)
        j = len(v) - 1
        while j >= 0:
            if v[j]:
                if j in piv:
                    b = piv[j]
                    c = v[j]
                    lc = LOG[c]
                    for i in range(j + 1):
                        if b[i]:
                            v[i] ^= EXP[lc + LOG[b[i]]]
                else:
                    ic = inv(v[j])
                    piv[j] = [mul(ic, x) for x in v]
                    r += 1
                    break
            j -= 1
    return r
