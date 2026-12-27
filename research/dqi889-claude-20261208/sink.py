"""Exact peephole pass on a kmx circuit: remove CCZ phases using products that the circuit computes anyway.

No qubit, bit or Toffoli is added.  Values are exact symbolic fingerprints (keyed hashes of the Boolean
expressions), so two equal fingerprints mean the same function of the inputs and of the measurement outcomes.
  * CCZ(a,b,c) with a&b zero                                  -> removed
  * CCZ(a,b,c) with a&b already held on a wire u (or a&b = 1) -> CZ u c   (or Z c)
  * CCZ(a,b,c) and a CCX(x,y,t) anywhere with x&y = a&b, some wire w != t holding c at that CCX
        -> CZ w t; CCX x y t; CZ w t      because  c*t_before + c*t_after = c*(x&y)
  * two CCZ with the same pair product and condition, the earlier third value still on wires at the later one
        -> one CCZ, with a CNOT pair around it
A CCZ is only moved to a place that runs whenever the CCZ ran: the conditions of the host are a subset of the
conditions of the CCZ and none of those bits is written in between.
usage: run(src_kmx, dst_kmx) -> stats
"""
import bisect
import collections
import hashlib

ONE = 1 << 64
LOW = ONE - 1
IGNORE = ('INFO_TAG', 'APPEND_TO_REGISTER', 'REGISTER', 'DEBUG_PRINT', 'NEG')


def _h(*parts):
    return int.from_bytes(hashlib.blake2b(repr(parts).encode(), digest_size=8).digest(), 'big') | 1


def AND(x, y):
    """Product of two values; bit 64 is the negation flag, the rest an atom (0 = the constant zero atom)."""
    xn, x0, yn, y0 = x >> 64, x & LOW, y >> 64, y & LOW
    if x0 == 0 or y0 == 0:
        core = 0
    elif x0 == y0:
        core = x0
    else:
        core = _h('&', x0, y0) if x0 < y0 else _h('&', y0, x0)
    return core ^ (y0 if xn else 0) ^ (x0 if yn else 0) ^ (ONE if (xn and yn) else 0)


class Trace:
    """Replays the circuit.  For every CCX and CCZ it yields
    (line, op, qubits, values before, condition bits, first line, suffix bit, block bits)."""

    def __init__(self, path):
        self.path = path
        self.h = collections.defaultdict(int)
        self.holders = collections.defaultdict(set)
        self.bitwrites = collections.defaultdict(list)
        self.on_read = None
        self.on_read_full = None     # like on_read, also op, bit operands, block conditions; before the op acts

    def set(self, q, v):
        old = self.h.get(q)
        if old is not None:
            self.holders[old].discard(q)
        self.h[q] = v
        self.holders[v].add(q)

    def __iter__(self):
        h = self.h
        qubits = set()
        regs = []
        with open(self.path) as f:
            for line in f:
                for t in line.split()[1:]:
                    if t[0] == 'q' and t[1:].isdigit():
                        qubits.add(t)
                if line.startswith('APPEND_TO_REGISTER'):
                    t = line.split()[1]
                    if t[0] == 'q':
                        regs.append(t)
        for q in qubits:
            self.set(q, 0)
        for q in regs:
            self.set(q, _h('in', q))
        stack = []       # (bit, line of its PUSH)
        written = []
        block = frozenset()
        with open(self.path) as f:
            for L, line in enumerate(f):
                p = line.split()
                if not p or p[0] in IGNORE:
                    continue
                op = p[0]
                if op == 'PUSH_CONDITION':
                    stack.append((p[1], L))
                    written.append(set())
                    block = frozenset(b for b, _ in stack)
                    continue
                if op == 'POP_CONDITION':
                    if stack:
                        stack.pop()
                        block = frozenset(b for b, _ in stack)
                        w = written.pop()
                        for q in w:
                            self.set(q, _h('pop', L, q))
                        if written:
                            written[-1] |= w
                    continue
                cond = None
                if len(p) >= 3 and p[-2] == 'if':
                    cond = p[-1]
                    p = p[:-2]
                qs = [t for t in p[1:] if t[0] == 'q']
                for t in p[1:]:
                    if t[0] == 'b':                # a listed bit operand is an output of the op
                        self.bitwrites[t].append(L)
                if self.on_read is not None:
                    if op == 'CX':
                        self.on_read(L, qs[:1])
                    elif op == 'CCX':
                        self.on_read(L, qs[:2])
                    elif op != 'X':
                        self.on_read(L, qs)
                if self.on_read_full is not None:
                    reads = qs[:1] if op == 'CX' else qs[:2] if op == 'CCX' else [] if op == 'X' else qs
                    if reads:
                        self.on_read_full(L, reads, op, [x for x in p[1:] if x[0] == 'b'], block | {cond} if cond else block)
                if op == 'CCX' or op == 'CCZ':
                    S = block | {cond} if cond else block
                    yield L, op, qs, [h[q] for q in qs], S, (stack[0][1] if stack else L), cond, block
                if op in ('Z', 'CZ', 'CCZ', 'Z_POW') or op.startswith('BIT_'):
                    continue
                if op in ('X', 'CX', 'CCX'):
                    changed = qs[-1:]
                else:
                    changed = list(qs)
                if cond is not None:
                    for q in changed:
                        self.set(q, _h('cond', L, q))
                elif op == 'X':
                    self.set(qs[0], h[qs[0]] ^ ONE)
                elif op == 'CX':
                    self.set(qs[1], h[qs[1]] ^ h[qs[0]])
                elif op == 'CCX':
                    self.set(qs[2], h[qs[2]] ^ AND(h[qs[0]], h[qs[1]]))
                elif op == 'SWAP':
                    a, b = h[qs[0]], h[qs[1]]
                    self.set(qs[0], b)
                    self.set(qs[1], a)
                elif op in ('R', 'HMR'):
                    self.set(qs[0], 0)
                    changed = qs[:1]
                else:
                    for q in qs:
                        self.set(q, _h('op', L, q))
                if written:
                    written[-1].update(changed)


def run(src, dst):
    st = collections.Counter()
    # pass 1: every CCZ, indexed by each of its three pair products
    ccz = {}
    need = collections.defaultdict(list)
    t1 = Trace(src)
    for L, op, qs, vs, S, first, cond, block in t1:
        if op == 'CCZ':
            ccz[L] = (qs, vs, S, first, cond)
            for i in range(3):
                need[AND(vs[(i + 1) % 3], vs[(i + 2) % 3])].append((L, i))
            st['ccz_seen'] += 1
    bitwrites = t1.bitwrites

    def quiet(bits, lo, hi):
        for b in bits:
            w = bitwrites.get(b)
            if w:
                k = bisect.bisect_left(w, lo)
                if k < len(w) and w[k] <= hi:
                    return False
        return True

    # pass 2: absorb into a held product, else into a Toffoli
    edit = {}                                      # CCZ line -> replacement text
    around = collections.defaultdict(list)         # CCX line -> [(wire, target, extra condition bits)]
    done = set()
    t2 = Trace(src)
    holders = t2.holders
    for L, op, qs, vs, S, first, cond, block in t2:
        if op == 'CCZ' and L not in done:
            for i in range(3):
                Z = AND(vs[(i + 1) % 3], vs[(i + 2) % 3])
                third = qs[i]
                tail = ' if %s\n' % cond if cond else '\n'
                if Z == 0:
                    edit[L] = ''
                    st['ccz_zero'] += 1
                elif Z == ONE:
                    edit[L] = 'Z %s%s' % (third, tail)
                    st['ccz_to_z'] += 1
                else:
                    u = min((w for w in holders.get(Z, ()) if w != third), key=lambda w: int(w[1:]), default=None)
                    if u is None:
                        continue
                    edit[L] = 'CZ %s %s%s' % (u, third, tail)
                    st['ccz_held_product'] += 1
                done.add(L)
                break
        elif op == 'CCX':
            Z = AND(vs[0], vs[1])
            if Z == 0 or Z not in need:
                continue
            target = qs[2]
            for P, i in need[Z]:
                if P in done:
                    continue
                _, pv, PS, pfirst, _ = ccz[P]
                if not S <= PS:
                    continue
                if not quiet(S | PS, min(first, pfirst), max(L, P)):
                    continue
                c = pv[i]
                if c == 0:
                    continue
                if c == ONE:
                    continue
                w = min((w for w in holders.get(c, ()) if w != target), key=lambda w: int(w[1:]), default=None)
                if w is None:
                    continue
                around[L].append((w, target, sorted(PS - block)))
                edit[P] = ''
                done.add(P)
                st['ccz_into_ccx'] += 1
                st['saved_x2'] += 1 if PS else 2
    # pass 3: merge the remaining CCZ pairs that share a pair product
    pending = {}                                   # (Z, condition) -> (line, third value, first line)
    t3 = Trace(src)
    holders = t3.holders
    for L, op, qs, vs, S, first, cond, block in t3:
        if op != 'CCZ' or L in done:
            continue
        merged = False
        for i in range(3):
            Z = AND(vs[(i + 1) % 3], vs[(i + 2) % 3])
            prev = pending.get((Z, S))
            if prev is None or prev[0] in done:
                continue
            P, c, pfirst = prev
            if not quiet(S, min(first, pfirst), L):
                continue
            d = qs[i]
            a, b = qs[(i + 1) % 3], qs[(i + 2) % 3]
            tail = ' if %s\n' % cond if cond else '\n'
            if c == vs[i]:
                edit[P] = ''
                edit[L] = ''
                st['ccz_pair_removed'] += 2
            else:
                w = min((w for w in holders.get(c, ()) if w != d), key=lambda w: int(w[1:]), default=None)
                if w is None:
                    continue
                edit[P] = ''
                edit[L] = 'CX %s %s\nCCZ %s %s %s%sCX %s %s\n' % (w, d, a, b, d, tail, w, d)
                st['ccz_merged'] += 1
            done.add(P)
            done.add(L)
            pending.pop((Z, S), None)
            merged = True
            break
        if not merged:
            for i in range(3):
                Z = AND(vs[(i + 1) % 3], vs[(i + 2) % 3])
                pending[(Z, S)] = (L, vs[i], first)
    with open(src) as f, open(dst, 'w') as g:
        for L, line in enumerate(f):
            if L in around:
                pre = []
                for w, target, extra in around[L]:
                    s = 'CZ %s %s\n' % (w, target)
                    for b in extra:
                        s = 'PUSH_CONDITION %s\n%sPOP_CONDITION\n' % (b, s)
                    pre.append(s)
                block = ''.join(pre)
                g.write(block + line + block)
            else:
                e = edit.get(L)
                g.write(line if e is None else e)
    st['ccz_removed'] = (st['ccz_zero'] + st['ccz_to_z'] + st['ccz_held_product'] + st['ccz_into_ccx']
                         + st['ccz_pair_removed'] + st['ccz_merged'])
    return dict(st)
