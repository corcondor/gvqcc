"""Differential test of fanout.py on random small kmx circuits: values and phase must match on every input."""
import random
import sys
import os
import itertools
import collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fanout

NQ, NR = 7, 4          # qubits, of which the first NR are input registers


def gen(rng, nops):
    lines = ['REGISTER r0\n'] + ['APPEND_TO_REGISTER q%d r0\n' % i for i in range(NR)]
    depth, nb = 0, 0
    bits = []
    for _ in range(nops):
        k = rng.random()
        q = rng.sample(range(NQ), 3)
        s = lambda i: 'q%d' % q[i]
        if k < 0.34:
            g = 'CCX %s %s %s' % (s(0), s(1), s(2))
        elif k < 0.52:
            g = 'CX %s %s' % (s(0), s(1))
        elif k < 0.57:
            g = 'X %s' % s(0)
        elif k < 0.63:
            g = 'CCZ %s %s %s' % (s(0), s(1), s(2))
        elif k < 0.66:
            g = 'CZ %s %s' % (s(0), s(1))
        elif k < 0.70:
            g = 'SWAP %s %s' % (s(0), s(1))
        elif k < 0.76:
            g = 'HMR %s b%d' % (s(0), nb)
            bits.append(nb)
            nb += 1
        elif k < 0.79:
            g = 'R %s' % s(0)
        elif k < 0.85 and bits:
            if depth < 2 and rng.random() < 0.6:
                lines.append('PUSH_CONDITION b%d\n' % rng.choice(bits))
                depth += 1
                continue
            if depth:
                lines.append('POP_CONDITION\n')
                depth -= 1
            continue
        elif k < 0.92 and bits:
            g = rng.choice(['CCX %s %s %s' % (s(0), s(1), s(2)), 'CZ %s %s' % (s(0), s(1)), 'CX %s %s' % (s(0), s(1))]) + ' if b%d' % rng.choice(bits)
        else:
            g = 'CCX %s %s %s' % (s(0), s(1), s(2))
        lines.append(g + '\n')
    lines += ['POP_CONDITION\n'] * depth
    return lines


def run(lines, inp, coins):
    v = [0] * NQ
    for i in range(NR):
        v[i] = inp >> i & 1
    bit = collections.defaultdict(int)
    ph = 0
    stack = []
    ci = 0
    for line in lines:
        p = line.split()
        op = p[0]
        if op in ('REGISTER', 'APPEND_TO_REGISTER'):
            continue
        if op == 'PUSH_CONDITION':
            stack.append(bit[p[1]])
            continue
        if op == 'POP_CONDITION':
            stack.pop()
            continue
        c = 1
        if len(p) >= 3 and p[-2] == 'if':
            c = bit[p[-1]]
            p = p[:-2]
        on = c and all(stack)
        q = [int(t[1:]) for t in p[1:] if t[0] == 'q']
        if op == 'HMR':
            m = coins[ci]
            ci += 1
            if on:
                bit[p[2]] = m
                ph ^= m & v[q[0]]
                v[q[0]] = 0
            continue
        if not on:
            continue
        if op == 'X':
            v[q[0]] ^= 1
        elif op == 'CX':
            v[q[1]] ^= v[q[0]]
        elif op == 'CCX':
            v[q[2]] ^= v[q[0]] & v[q[1]]
        elif op == 'CZ':
            ph ^= v[q[0]] & v[q[1]]
        elif op == 'Z':
            ph ^= v[q[0]]
        elif op == 'CCZ':
            ph ^= v[q[0]] & v[q[1]] & v[q[2]]
        elif op == 'SWAP':
            v[q[0]], v[q[1]] = v[q[1]], v[q[0]]
        elif op == 'R':
            v[q[0]] = 0
        else:
            raise ValueError(op)
    return tuple(v), ph


def main(trials=3000):
    tmp = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_fo_test')
    os.makedirs(tmp, exist_ok=True)
    src, dst = os.path.join(tmp, 'a.kmx'), os.path.join(tmp, 'b.kmx')
    total = collections.Counter()
    for t in range(trials):
        rng = random.Random(t)
        lines = gen(rng, rng.choice([10, 20, 40, 90]))
        with open(src, 'w') as f:
            f.writelines(lines)
        st = fanout.run(src, dst)
        total.update(st)
        with open(dst) as f:
            new = f.readlines()
        nh = sum(1 for l in lines if l.startswith('HMR'))
        for inp in range(2 ** NR):
            for rep in range(3):
                coins = [rng.getrandbits(1) for _ in range(nh)]
                a, b = run(lines, inp, coins), run(new, inp, coins)
                if a != b:
                    print('MISMATCH trial', t, 'input', inp, a, b, st)
                    sys.exit(1)
    print('OK', trials, 'circuits;', dict(total))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3000)
