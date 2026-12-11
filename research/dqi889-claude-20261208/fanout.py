"""Exact peephole pass on a kmx circuit: Toffoli gates that are provably redundant without any helper qubit.

Value fingerprints (random hashes of Boolean functions, as in retention passes) identify unconditional
top-level CCX/CCZ gates whose product is already known:
  * a control that is constant, or two controls equal or complementary      -> delete, or replace by a CNOT;
  * the same product XORed into several targets                             -> computed once at one of the places
    and copied with CNOT pairs (CX t u; CCX a b t; CX t u).  An XOR into a target may be moved across any gates that
    do not read or overwrite that target (further XORs into it commute);
  * the same product XORed twice into one target                            -> both removed;
  * the same CCZ phase applied twice (phases commute with everything)       -> both removed.
No qubit, bit or condition is added.  usage: run(src_kmx, dst_kmx) -> stats
"""
import random
import collections

SKIP = ('INFO_TAG', 'APPEND_TO_REGISTER', 'REGISTER', 'DEBUG_PRINT', 'BIT_INVERT', 'BIT_STORE0', 'BIT_STORE1', 'NEG')
ONE = 1 << 64
LOW = ONE - 1


def plan(path, seed=20261208):
    rnd = random.Random(seed).getrandbits
    h = collections.defaultdict(int)
    with open(path) as f:
        for line in f:
            if line[0] == 'A':
                p = line.split()
                if p[1][0] == 'q':
                    h[p[1]] = rnd(64)
    memo = {}
    read = collections.defaultdict(lambda: -1)   # qubit -> last line that reads or overwrites it
    group = {}                                   # product -> [line, a, b, set of targets]
    cczs = {}                                    # triple product -> line
    edit = {}                                    # line -> ('del',) | ('cx', control, target) | ('fan', [line, a, b, targets])
    st = collections.Counter()
    depth = 0
    written = []

    def AND(x, y):
        xn, x0, yn, y0 = x >> 64, x & LOW, y >> 64, y & LOW
        if x0 == 0 or y0 == 0 or x0 == y0:
            core = x0 if x0 == y0 else 0
        else:
            k = (x0, y0) if x0 < y0 else (y0, x0)
            core = memo.get(k)
            if core is None:
                core = memo[k] = rnd(64)
        return core ^ (y0 if xn else 0) ^ (x0 if yn else 0) ^ (ONE if (xn and yn) else 0)

    def wrote(*qs):
        if written:
            written[-1].update(qs)

    with open(path) as f:
        for L, line in enumerate(f):
            p = line.split()
            if not p:
                continue
            op = p[0]
            if op in SKIP:
                continue
            if op == 'PUSH_CONDITION':
                depth += 1
                written.append(set())
                continue
            if op == 'POP_CONDITION':
                if depth:
                    depth -= 1
                    w = written.pop()
                    for q in w:
                        h[q] = rnd(64)
                    if written:
                        written[-1] |= w
                continue
            cond = None
            if len(p) >= 3 and p[-2] == 'if':
                cond = p[-1]
                p = p[:-2]
            qs = [t for t in p[1:] if t[0] == 'q']
            if op in ('Z', 'CZ', 'CCZ', 'Z_POW'):
                for q in qs:
                    read[q] = L
                if op == 'CCZ' and cond is None and depth == 0:
                    x, y, z = sorted((h[q] for q in qs), key=lambda v: (v & LOW, v >> 64))
                    if x == 0 or y == 0 or z == 0:
                        edit[L] = ('del',)
                        st['ccz_zero'] += 1
                        continue
                    if (x & LOW) and (y & LOW) and (z & LOW) and len({x & LOW, y & LOW, z & LOW}) == 3:
                        Q = AND(AND(x, y), z)
                        other = cczs.pop(Q, None)
                        if other is None:
                            cczs[Q] = L
                        else:
                            edit[other] = ('del',)
                            edit[L] = ('del',)
                            st['ccz_pair_removed'] += 2
                continue
            if cond is not None:
                # conditional value gate: its result is unknown afterwards
                if op in ('X', 'CX', 'CCX'):
                    for q in qs[:-1]:
                        read[q] = L
                    h[qs[-1]] = rnd(64)
                    wrote(qs[-1])
                else:
                    for q in qs:
                        read[q] = L
                        h[q] = rnd(64)
                    wrote(*qs)
                continue
            if op == 'X':
                h[qs[0]] ^= ONE
                wrote(qs[0])
            elif op == 'CX':
                read[qs[0]] = L
                h[qs[1]] ^= h[qs[0]]
                wrote(qs[1])
            elif op == 'CCX':
                a, b, t = qs
                x, y = h[a], h[b]
                P = AND(x, y)
                x0, y0 = x & LOW, y & LOW
                if x0 == 0 or y0 == 0 or x0 == y0:
                    if P == 0:
                        edit[L] = ('del',)
                        st['ccx_zero'] += 1
                        continue
                    c = a if P == x else b if P == y else None
                    if c is not None:
                        edit[L] = ('cx', c, t)
                        st['ccx_to_cx'] += 1
                        read[c] = L
                        h[t] ^= P
                        wrote(t)
                        continue
                    read[a] = read[b] = L
                    h[t] ^= P
                    wrote(t)
                    continue
                done = False
                if depth == 0:
                    g = group.get(P)
                    if g is not None:
                        L1, a1, b1, tg = g
                        if t != a1 and t != b1 and read[t] <= L1:
                            # move this XOR back to the earlier gate
                            tg ^= {t}
                            edit[L] = ('del',)
                            edit[L1] = ('fan', g)
                            st['moved_back'] += 1
                            done = True
                        elif all(read[u] <= L1 and u != a and u != b for u in tg):
                            # move the earlier gate (with all its copies) forward to this one
                            edit[L1] = ('del',)
                            g2 = [L, a, b, tg ^ {t}]
                            group[P] = g2
                            edit[L] = ('fan', g2)
                            read[a] = read[b] = L
                            st['moved_forward'] += 1
                            done = True
                    if not done:
                        group[P] = [L, a, b, {t}]
                        read[a] = read[b] = L
                else:
                    read[a] = read[b] = L
                h[t] ^= P
                wrote(t)
            elif op == 'SWAP':
                a, b = qs
                read[a] = read[b] = L
                h[a], h[b] = h[b], h[a]
                wrote(a, b)
            elif op in ('R', 'HMR'):
                read[qs[0]] = L
                h[qs[0]] = 0
                wrote(qs[0])
            elif op == 'CSWAP':
                c, a, b = qs
                read[c] = read[a] = read[b] = L
                P = AND(h[c], h[a] ^ h[b])
                h[a] ^= P
                h[b] ^= P
                wrote(a, b)
            else:
                for q in qs:
                    read[q] = L
                    h[q] = rnd(64)
                wrote(*qs)
    return edit, st


def gates(e):
    """Replacement text for one edited line ('' removes it)."""
    if e[0] == 'del':
        return ''
    if e[0] == 'cx':
        return 'CX %s %s\n' % (e[1], e[2])
    _, a, b, tg = e[1]
    if not tg:
        return ''
    order = sorted(tg, key=lambda q: int(q[1:]))
    t, rest = order[0], order[1:]
    copy = ''.join('CX %s %s\n' % (t, u) for u in rest)
    return copy + 'CCX %s %s %s\n' % (a, b, t) + copy


def apply(src, dst, edit):
    with open(src) as f, open(dst, 'w') as g:
        for L, line in enumerate(f):
            e = edit.get(L)
            g.write(line if e is None else gates(e))


def run(src, dst):
    edit, st = plan(src)
    apply(src, dst, edit)
    removed = 0
    for L, e in edit.items():
        if e[0] in ('del', 'cx'):
            removed += 1
        elif not e[1][3]:
            removed += 1
    st['toffolis_removed'] = removed
    return dict(st)
