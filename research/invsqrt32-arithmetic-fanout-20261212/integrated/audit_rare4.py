"""Check all-input, all-measurement equivalence for the 5-to-4 CCX patch.

python audit_rare4.py parent.kmb child.kmb
Uses only kickmix for parsing and NumPy to build the initial x masks.
Every polynomial variable represents an independent classical bit. Outside the
edited gates a fresh symbol represents each HMR output. This can only enlarge
the set of classical histories. Boolean coefficients are bitsets over x.
"""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

import kickmix
import numpy as np

N = 3133452
ALL = (1 << N) - 1
ONE = {frozenset(): ALL}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def scalar(mask):
    return {frozenset(): mask} if mask else {}


def unknown(name):
    return {frozenset([name]): ALL}


def add(a, b):
    if not a:
        return b
    if not b:
        return a
    out = a.copy()
    for m, x in b.items():
        z = out[m] ^ x if m in out else x
        if z:
            out[m] = z
        else:
            out.pop(m, None)
    return out


def mul(a, b):
    if a is ONE:
        return b
    if b is ONE:
        return a
    out = {}
    for m, x in a.items():
        for k, y in b.items():
            mk = m | k
            product = y if x is ALL else x if y is ALL else (x & y)
            z = out[mk] ^ product if mk in out else product
            if z:
                out[mk] = z
            else:
                out.pop(mk, None)
    return out


class State:
    def __init__(self):
        xs = np.arange(1, N + 1, dtype=np.uint32)
        self.q = [
            scalar(
                int.from_bytes(np.packbits(xs >> j & 1, bitorder="little"), "little")
            )
            for j in range(22)
        ] + [{} for j in range(14)]
        self.bits = {}
        self.stack = [ONE]
        self.sign = {}
        self.rot = []
        self.hmr = []
        self.clock = 0

    def fork(self):
        other = object.__new__(State)
        other.__dict__ = self.__dict__.copy()
        for k in ("q", "bits", "stack", "rot", "hmr"):
            setattr(other, k, getattr(self, k).copy())
        return other

    def apply(self, sequence, edited=False):
        for row in sequence:
            self.clock += 1
            check(sum(map(len, self.q)) < 256, "unexpected data polynomial growth")
            gate, _, b = row.partition(" if ")
            op, *args = gate.split()
            enabled = self.stack[-1]
            if b:
                enabled = mul(enabled, self.bits.get(b, {}))
            if op == "PUSH_CONDITION":
                self.stack.append(enabled)
                continue
            if op == "POP_CONDITION":
                self.stack.pop()
                continue
            if op in {"BIT_INVERT", "HMR"}:
                key = args[-1]
                if op == "HMR":
                    i = int(args[0][1:])
                    if edited:
                        check(enabled == ONE, "conditional HMR in edited region")
                        self.hmr.append(key)
                        self.bits[key] = unknown("coin_" + key)
                        self.sign = add(self.sign, mul(self.q[i], self.bits[key]))
                    self.q[i] = mul(self.q[i], add(ONE, enabled))
                else:
                    self.bits[key] = add(self.bits.get(key, {}), enabled)
                if not edited and op == "HMR":
                    # A fresh variable also covers a prior value retained by a
                    # disabled instruction. Identical versions stay correlated.
                    self.bits[key] = unknown((key, self.clock))
                continue
            wires = [int(x[1:]) for x in args if x.startswith("q")]
            if op in {"SWAP", "CSWAP"}:
                i, j = wires[-2:]
                v = mul(enabled, add(self.q[i], self.q[j]))
                if op == "CSWAP":
                    v = mul(v, self.q[wires[0]])
                self.q[i], self.q[j] = add(self.q[i], v), add(self.q[j], v)
            elif op in {"X", "CX", "CCX"}:
                v = enabled
                for i in wires[:-1]:
                    v = mul(v, self.q[i])
                i = wires[-1]
                self.q[i] = add(self.q[i], v)
            elif op in {"NEG", "Z", "CZ", "CCZ"}:
                if edited:
                    v = enabled
                    for i in wires:
                        v = mul(v, self.q[i])
                    self.sign = add(self.sign, v)
            elif op == "Z_POW":
                if edited:
                    p = mul(enabled, self.q[wires[0]])
                    check(all(not m for m in p), "coin-dependent edited rotation")
                    self.rot.append((Fraction(args[1]), p.get(frozenset(), 0)))
            else:
                raise ValueError(row)
        check(self.stack == [ONE], "unclosed condition")


def audit(parent, child):
    p, c = [str(kickmix.Circuit.from_file(f)).splitlines() for f in (parent, child)]
    check(
        p[:23]
        == [f"APPEND_TO_REGISTER q{k} r0" for k in range(22)] + ['REGISTER r0 "x"'],
        "initial layout",
    )
    i = p.index("HMR q19 b1718") + 3
    j = p.index("CCZ q32 q33 q21 if b522", i) + 1
    k = p.index("CZ q24 q1 if b526", j)
    # The patch inserts exactly five sign gates before this unchanged CZ.
    e = c.index("CZ q24 q1 if b526", i)
    d = e - 5
    b = d - (k - j)
    check(p[:i] == c[:i] and p[j:k] == c[b:d] and p[k:] == c[e:], "external edits")
    check(
        not any(set(r.split()) & {"b521", "b522"} for r in c[b:]), "live derived bits"
    )
    check(all(r.split()[0] in {"CZ", "Z"} for r in c[d:e]), "tail edit not diagonal")
    old = State()
    old.apply(p[23:i])
    new = old.fork()
    old.apply(p[i:j], True)
    new.apply(c[i:b], True)
    check(old.q == new.q, "different data after patch")
    check(old.hmr == new.hmr == ["b518", "b519", "b520"], "unexpected HMR order")
    check(
        all(
            old.bits.get(t, {}) == new.bits.get(t, {})
            for t in (set(old.bits) | set(new.bits)) - {"b521", "b522"}
        ),
        "different live classical bits",
    )
    check(len(old.rot) == 3 and len(new.rot) == 4, "unexpected number of rotations")
    check(old.rot[1:] == new.rot[1::2], "changed general rotations")
    check(old.rot[0][0] == new.rot[0][0] == new.rot[2][0] == Fraction(7, 4), "T angles")
    a, h = new.rot[0][1], new.rot[2][1]
    check(not (a & h) and (a | h) == old.rot[0][1], "T predicates fail disjoint union")
    new.sign = add(new.sign, old.sign)
    outstanding = len(new.sign)
    new.apply(c[b:d])
    new.apply(c[d:e], True)
    check(not new.sign, "uncancelled HMR dependence")
    return dict(
        status="PASS",
        inputs=N,
        all_classical_histories=True,
        parent_sha256=hashlib.sha256(Path(parent).read_bytes()).hexdigest(),
        child_sha256=hashlib.sha256(Path(child).read_bytes()).hexdigest(),
        unchanged_general_rotations=2,
        disjoint_T_partition=True,
        pending_sign_coefficients_before_tail=outstanding,
        remaining_sign_coefficients=0,
    )


if __name__ == "__main__":
    print(json.dumps(audit(*sys.argv[1:]), indent=2))
