"""satp2 (own code, w_push34; CNF builder follows w_push33 satp.py): prove "latched measured value == const XOR wires"
on a cone file written by prove.cpp.  Every wire/bit first used inside the window is a FREE variable, so UNSAT proves the
relocation for every state at the window start (every input, every measurement outcome).  SAT only means this window does
not imply it.  usage: python -I satp2.py cone.txt"""
import sys
import time

from pysat.solvers import Solver

OP_X, OP_R, OP_CX, OP_SWAP, OP_CCX, OP_CCZ, OP_CSWAP, OP_BS0, OP_BS1, OP_BINV, OP_HMR = 17, 18, 33, 34, 49, 48, 50, 64, 65, 66, 80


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

    def ITE(self, s, a, b):
        return self.XOR(b, self.AND(s, self.XOR(a, b)))


def main(path, budget_conflicts=None):
    f = open(path).read().splitlines()
    head = f[0].split()
    const = int(head[head.index('const') + 1])
    comb = [int(x) for x in head[head.index('comb') + 1:head.index('nq')]]
    C = Cnf()
    Q, B, push = {}, {}, {}

    def q(w):
        if w not in Q:
            Q[w] = C.var()
        return Q[w]

    def b(i):
        if i not in B:
            B[i] = C.var()
        return B[i]

    def eff_of(tok):
        e = C.T
        for k in range(int(tok[0])):
            bit, ng, pos = int(tok[1 + 3 * k]), int(tok[2 + 3 * k]), int(tok[3 + 3 * k])
            v = push[pos] if pos >= 0 else b(bit)
            e = C.AND(e, -v if ng else v)
        return e

    virt = None
    for ln in f[1:]:
        t = ln.split()
        if t[0] == 'F':
            push[int(t[1])] = C.var()
            continue
        if t[0] == 'P':
            push[int(t[1])] = b(int(t[2]))
            continue
        if t[0] == 'V':
            virt = q(int(t[1]))
            continue
        if t[0] == 'Z':
            Q[int(t[1])] = C.F
            continue
        if t[0] == 'K':
            B[int(t[1])] = C.T if int(t[2]) else C.F
            continue
        base, q0, q1, q2, bit = (int(x) for x in t[1:6])
        e = eff_of(t[6:])
        if base == OP_X:
            Q[q0] = C.XOR(q(q0), e)
        elif base == OP_CX:
            Q[q1] = C.XOR(q(q1), C.AND(e, q(q0)))
        elif base == OP_CCX:
            Q[q2] = C.XOR(q(q2), C.AND(e, C.AND(q(q0), q(q1))))
        elif base == OP_R:
            Q[q0] = C.AND(q(q0), -e)
        elif base == OP_HMR:
            Q[q0] = C.AND(q(q0), -e)
            B[bit] = C.ITE(e, C.var(), b(bit))
        elif base == OP_SWAP:
            d = C.AND(e, C.XOR(q(q0), q(q1)))
            Q[q0], Q[q1] = C.XOR(q(q0), d), C.XOR(q(q1), d)
        elif base == OP_CSWAP:
            d = C.AND(e, C.AND(q(q0), C.XOR(q(q1), q(q2))))
            Q[q1], Q[q2] = C.XOR(q(q1), d), C.XOR(q(q2), d)
        elif base == OP_BS0:
            B[bit] = C.AND(b(bit), -e)
        elif base == OP_BS1:
            B[bit] = -C.AND(-b(bit), -e)
        elif base == OP_BINV:
            B[bit] = C.XOR(b(bit), e)
        else:
            raise SystemExit('op %d' % base)
    assert virt is not None, 'no latch line'
    viol = C.XOR(virt, C.T if const else C.F)
    for w in comb:
        viol = C.XOR(viol, q(w))
    print('vars %d clauses %d' % (C.n, len(C.cl)), flush=True)
    if viol == C.F:
        print('UNSAT (by simplification)')
        return
    t0 = time.time()
    with Solver(name='cd15', bootstrap_with=C.cl) as s:
        s.add_clause([viol])
        r = s.solve()
    print(('SAT (window does not imply it)' if r else 'UNSAT = PROVED for all states at window start'), 'in %.1f s' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
