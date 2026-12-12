"""Symbolic all-input, all-measurement equivalence engine adapted from audit_rare4.py.
Original builder Syed Asad Ali. See NOTICE.
Modified for exact conditional bit retention. Run via certify.py.
Uses only kickmix for parsing and NumPy to build the initial x masks.
Every polynomial variable represents an independent classical bit. Outside the
edited gates a fresh symbol represents each HMR coin. Its guard preserves
the old bit in disabled histories. Boolean coefficients are bitsets over x.
"""
from fractions import Fraction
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
        self.q = [scalar(int.from_bytes(np.packbits(xs >> j & 1, bitorder='little'), 'little'))
                  for j in range(22)] + [{} for j in range(14)]
        self.bits = {}
        self.stack = [ONE]
        self.sign = {}
        self.rot = []
        self.hmr = []
        self.clock = 0

    def fork(self):
        other = object.__new__(State)
        other.__dict__ = self.__dict__.copy()
        for k in ('q', 'bits', 'stack', 'rot', 'hmr'):
            setattr(other, k, getattr(self, k).copy())
        return other

    def apply(self, sequence, edited=False):
        for row in sequence:
            self.clock += 1
            check(sum(map(len,self.q)) < 1800, f"unexpected data polynomial growth {self.clock}")
            gate, _, b = row.partition(' if ')
            op, *args = gate.split()
            enabled = self.stack[-1]
            if b:
                enabled = mul(enabled, self.bits.get(b, {}))
            if op == 'PUSH_CONDITION':
                self.stack.append(enabled)
                continue
            if op == 'POP_CONDITION':
                self.stack.pop()
                continue
            if op in {'BIT_INVERT', 'HMR'}:
                key = args[-1]
                if op == 'HMR':
                    i = int(args[0][1:])
                    if edited:
                        # Disabled measurements preserve previous classical values.
                        self.hmr.append(key)
                        self.bits[key] = add(mul(enabled, unknown("coin_" + key)), mul(add(ONE,enabled),self.bits.get(key,{})))
                        self.sign = add(self.sign, mul(mul(self.q[i], enabled), self.bits[key]))
                    self.q[i] = mul(self.q[i], add(ONE, enabled))
                else:
                    self.bits[key] = add(self.bits.get(key, {}), enabled)
                if not edited and op=='HMR':
                    # Preserve the exact guard and previous bit for a
                    # disabled instruction. Identical versions stay correlated.
                    self.bits[key] = add(mul(enabled, unknown((key, self.clock))), mul(add(ONE,enabled),self.bits.get(key,{})))
                continue
            wires = [int(x[1:]) for x in args if x.startswith('q')]
            if op in {'SWAP', 'CSWAP'}:
                i, j = wires[-2:]
                v = mul(enabled, add(self.q[i], self.q[j]))
                if op == 'CSWAP':
                    v = mul(v, self.q[wires[0]])
                self.q[i], self.q[j] = add(self.q[i], v), add(self.q[j], v)
            elif op in {'X', 'CX', 'CCX'}:
                v = enabled
                for i in wires[:-1]:
                    v = mul(v, self.q[i])
                i = wires[-1]
                self.q[i] = add(self.q[i], v)
            elif op in {'NEG', 'Z', 'CZ', 'CCZ'}:
                if edited:
                    v = enabled
                    for i in wires:
                        v = mul(v, self.q[i])
                    self.sign = add(self.sign, v)
            elif op == 'Z_POW':
                if edited:
                    p = mul(enabled, self.q[wires[0]])
                    check(all(not m for m in p), 'coin-dependent edited rotation')
                    self.rot.append((Fraction(args[1]), p.get(frozenset(), 0)))
            else:
                raise ValueError(row)
        check(self.stack == [ONE], 'unclosed condition')



