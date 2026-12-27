"""Differential test of sink.py (alone and after fanout.py): values and phase must match on every input."""
import collections
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fanout
import sink
from test_fanout import run, NQ, NR


def gen(rng, nops):
    lines = ['REGISTER r0\n'] + ['APPEND_TO_REGISTER q%d r0\n' % i for i in range(NR)]
    depth, nb, bits = 0, 0, []
    pool = [tuple(rng.sample(range(NQ), 2)) for _ in range(3)]      # a few pairs, so that products repeat
    for _ in range(nops):
        k = rng.random()
        if rng.random() < 0.7:
            a, b = rng.choice(pool)
            c = rng.choice([i for i in range(NQ) if i not in (a, b)])
        else:
            a, b, c = rng.sample(range(NQ), 3)
        s = ['q%d' % a, 'q%d' % b, 'q%d' % c]
        suffix = ' if b%d' % rng.choice(bits) if bits and rng.random() < 0.18 else ''
        if k < 0.24:
            g = 'CCX %s %s %s' % tuple(s) + suffix
        elif k < 0.50:
            rng.shuffle(s)
            g = 'CCZ %s %s %s' % tuple(s) + suffix
        elif k < 0.64:
            x, y = rng.sample(range(NQ), 2)
            g = 'CX q%d q%d' % (x, y)
        elif k < 0.67:
            g = 'X q%d' % rng.randrange(NQ)
        elif k < 0.70:
            x, y = rng.sample(range(NQ), 2)
            g = 'SWAP q%d q%d' % (x, y)
        elif k < 0.78:
            if bits and rng.random() < 0.15:
                reuse = rng.choice(bits)            # a bit measured again (conditions must not move across this)
            else:
                reuse = nb
                bits.append(nb)
                nb += 1
            g = 'HMR q%d b%d' % (rng.randrange(NQ), reuse)
        elif k < 0.80:
            g = 'R q%d' % rng.randrange(NQ)
        elif k < 0.90 and bits:
            if depth < 2 and rng.random() < 0.6:
                lines.append('PUSH_CONDITION b%d\n' % rng.choice(bits))
                depth += 1
            elif depth:
                lines.append('POP_CONDITION\n')
                depth -= 1
            continue
        else:
            g = 'CZ %s %s' % (s[0], s[1]) + suffix
        lines.append(g + '\n')
    lines += ['POP_CONDITION\n'] * depth
    return lines


def main(trials=4000, offset=0):
    tmp = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_sk_test')
    os.makedirs(tmp, exist_ok=True)
    src, mid, dst = (os.path.join(tmp, n) for n in ('a.kmx', 'm.kmx', 'b.kmx'))
    total = collections.Counter()
    for t in range(offset, offset + trials):
        rng = random.Random(t)
        lines = gen(rng, rng.choice([10, 20, 40, 90]))
        with open(src, 'w') as f:
            f.writelines(lines)
        chain = t % 2
        if chain:
            fanout.run(src, mid)
        st = sink.run(mid if chain else src, dst)
        total.update(st)
        with open(dst) as f:
            new = f.readlines()
        nh = sum(1 for l in lines if l.startswith('HMR'))
        for inp in range(2 ** NR):
            for rep in range(6):
                coins = [rng.getrandbits(1) for _ in range(nh)]
                a, b = run(lines, inp, coins), run(new, inp, coins)
                if a != b:
                    print('MISMATCH trial', t, 'input', inp, a, b, st)
                    sys.exit(1)
    print('OK', trials, 'circuits;', dict(total))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4000, int(sys.argv[2]) if len(sys.argv) > 2 else 0)
