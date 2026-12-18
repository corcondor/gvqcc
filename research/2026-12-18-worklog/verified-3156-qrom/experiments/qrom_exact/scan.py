from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import sys, hashlib, kickmix as km

parent = Path(sys.argv[1])
assert (
    hashlib.sha256(parent.read_bytes()).hexdigest()
    == "5b16f31a32f9e3d1272e9c76d3a7c321c5cc90ca4b5549471baf299c9d480efa"
)
d = [""] + str(km.Circuit.from_file(str(parent))).splitlines()


def add(a, b):
    return a ^ b


def mul(a, b):
    x = set()
    for i in a:
        for j in b:
            x.symmetric_difference_update([i | j])
    return frozenset(x)


I = frozenset([frozenset()])
zero = frozenset()


def bit(i):
    return frozenset([frozenset([i])])


def prob(g):
    z = {}
    for u in g:
        for w, c in list(z.items()):
            z[w | u] = z.get(w | u, 0) - 2 * c
        z[u] = z.get(u, 0) + 1
    return sum(F(c, 1 << len(w)) for w, c in z.items())


def G(g):
    return "^".join(".".join(map(str, sorted(q))) or "1" for q in g) or "0"


def trace(d):
    b = defaultdict(frozenset)
    stack = []
    h = I
    for i, line in enumerate(d[1:], 1):
        op, *p = line.split()
        if op in ("REGISTER", "APPEND_TO_REGISTER"):
            continue
        if op == "POP_CONDITION":
            h = stack.pop()
            continue
        g = h
        if "if" in p:
            g = mul(h, b[int(p[-1][1:])])
            p = p[:-2]
        if op == "PUSH_CONDITION":
            stack.append(h)
            h = g
            continue
        a = [int(z[1:]) for z in p if z[0] in "bq"]
        t = a[-1] if a else None
        if op == "BIT_INVERT":
            b[t] ^= g
        elif op == "HMR":
            b[t] = mul(I ^ g, b[t]) ^ mul(g, bit(t))
        yield i, op, a, g
