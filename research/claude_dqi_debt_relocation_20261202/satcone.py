"""satcone (own code, w_push34): SAT proof of a rewrite on a cone dumped by prove.cpp.
Every wire/bit first used in the window is free except wires listed Z (statically zero at the window start), so UNSAT
proves the property for every state at the window start: every input and every measurement outcome.
usage: python -I satcone.py cone-file [cone-file ...]"""
import sys
import time

from pysat.solvers import Solver

POP, X, R, CX, SWAP, CCX, CSWAP, BS0, BS1, BINV, HMR = 1, 17, 18, 33, 34, 49, 50, 64, 65, 66, 80


class Cnf:
    def __init__(self):
        self.n = 1
        self.cl = [[1]]
        self.T, self.F = 1, -1
        self.cache = {}

    def var(self):
        self.n += 1
        return self.n

    def AND(self, a, b):
        if a == self.F or b == self.F or a == -b:
            return self.F
        if a == self.T:
            return b
        if b == self.T or a == b:
            return a
        k = ('&', min(a, b), max(a, b))
        if k not in self.cache:
            c = self.var()
            self.cl += [[-c, a], [-c, b], [c, -a, -b]]
            self.cache[k] = c
        return self.cache[k]

    def XOR(self, a, b):
        if a == self.F:
            return b
        if b == self.F:
            return a
        if a == self.T:
            return -b
        if b == self.T:
            return -a
        if a == b:
            return self.F
        if a == -b:
            return self.T
        s = 1
        if a < 0:
            a, s = -a, -s
        if b < 0:
            b, s = -b, -s
        k = ('^', min(a, b), max(a, b))
        if k not in self.cache:
            c = self.var()
            self.cl += [[-c, a, b], [-c, -a, -b], [c, -a, b], [c, a, -b]]
            self.cache[k] = c
        return s * self.cache[k]

    def OR(self, a, b):
        return -self.AND(-a, -b)


def prove(path):
    lines = open(path).read().splitlines()
    g = lines[0].split()
    typ, gbase, g0, g1, g2, ghc, gcond = g[1], int(g[2]), int(g[3]), int(g[4]), int(g[5]), int(g[6]), int(g[7])
    comb = [int(x) for x in g[8:]]
    nq = int(lines[1].split()[1])
    C = Cnf()
    Q, B = {}, {}

    def q(w):
        if w not in Q:
            Q[w] = C.var()
        return Q[w]

    def b(i):
        if i not in B:
            B[i] = C.var()
        return B[i]

    def condlit(c):
        v = b(c & 0x7FFFFFFF)
        return -v if c >> 31 else v

    stack = [C.T]
    for ln in lines[2:]:
        t = ln.split()
        if t[0] == 'Z':
            Q[int(t[1])] = C.F
            continue
        base, op, q0, q1, q2, bit, cond = (int(x) for x in t[1:8])
        if base == POP:
            if op & 128:
                stack.append(C.AND(stack[-1], condlit(cond)))
            elif len(stack) > 1:
                stack.pop()
            continue
        e = C.AND(stack[-1], condlit(cond)) if op & 128 else stack[-1]
        if base == X:
            Q[q0] = C.XOR(q(q0), e)
        elif base == CX:
            Q[q1] = C.XOR(q(q1), C.AND(e, q(q0)))
        elif base == CCX:
            Q[q2] = C.XOR(q(q2), C.AND(e, C.AND(q(q0), q(q1))))
        elif base == R:
            Q[q0] = C.AND(q(q0), -e)
        elif base == HMR:
            Q[q0] = C.AND(q(q0), -e)
            B[bit] = C.OR(C.AND(e, C.var()), C.AND(-e, b(bit)))
        elif base == SWAP:
            d = C.AND(e, C.XOR(q(q0), q(q1)))
            Q[q0], Q[q1] = C.XOR(q(q0), d), C.XOR(q(q1), d)
        elif base == CSWAP:
            d = C.AND(e, C.AND(q(q0), C.XOR(q(q1), q(q2))))
            Q[q1], Q[q2] = C.XOR(q(q1), d), C.XOR(q(q2), d)
        elif base == BS0:
            B[bit] = C.AND(b(bit), -e)
        elif base == BS1:
            B[bit] = C.OR(b(bit), e)
        elif base == BINV:
            B[bit] = C.XOR(b(bit), e)
        else:
            raise SystemExit('unknown op %d' % base)
    cm = C.AND(stack[-1], condlit(gcond)) if ghc else stack[-1]
    a, c = q(g0), q(g1)
    if typ == 'A':
        viol = C.AND(a, -c)
    elif typ == 'B':
        viol = C.AND(c, -a)
    else:
        if typ == 'L':
            v = C.AND(a, c) if gbase == CCX else C.AND(a, C.XOR(c, q(g2)))
            for w in comb:
                v = C.XOR(v, q(w) if w < nq else C.T)
        else:  # P: product (and third operand) is zero
            v = C.AND(a, c)
            if gbase == 0x30:
                v = C.AND(v, q(g2))
        viol = v
    viol = C.AND(viol, cm)
    t0 = time.time()
    with Solver(name='g4', bootstrap_with=C.cl) as s:
        sat = s.solve(assumptions=[viol])
    print(f'{path}: {typ} vars {C.n} clauses {len(C.cl)} -> {"SAT (window does not imply it)" if sat else "UNSAT: PROVEN"} ({time.time() - t0:.1f} s)', flush=True)
    return not sat


if __name__ == '__main__':
    results = [prove(p) for p in sys.argv[1:]]
    print(f'proven {sum(results)} / {len(results)}')
