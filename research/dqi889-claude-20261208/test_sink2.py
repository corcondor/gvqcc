"""Differential test of sink2.py: values and phase must match on every input."""
import collections
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fanout
import sink2
import test_fanout
import test_sink


def main(trials, offset=0, nr=4):
    test_fanout.NR = test_sink.NR = nr
    tmp = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_sk2_test')
    os.makedirs(tmp, exist_ok=True)
    src, mid, dst = (os.path.join(tmp, n) for n in ('a.kmx', 'm.kmx', 'b.kmx'))
    total = collections.Counter()
    for t in range(offset, offset + trials):
        rng = random.Random(t)
        lines = test_sink.gen(rng, rng.choice([10, 20, 40, 90]))
        # also exact repeats of earlier gates at later places, the case the moves are for
        extra = [l for l in lines if l.startswith('CCX')]
        for _ in range(rng.randrange(0, 12)):
            if extra:
                g = rng.choice(extra).split()
                if rng.random() < 0.7:
                    g[3] = 'q%d' % rng.choice([i for i in range(test_fanout.NQ) if 'q%d' % i not in g[1:3]])
                lines.insert(rng.randrange(len(lines) - 1, len(lines)) if rng.random() < 0.3 else rng.randrange(test_fanout.NR + 1, len(lines)), ' '.join(g) + '\n')
        # measurements shortly after a Toffoli target, the case measured_ccx is for
        for k in range(rng.randrange(0, 5)):
            spots = [i for i, l in enumerate(lines) if l.startswith('CCX')]
            if spots:
                i = rng.choice(spots)
                lines.insert(min(len(lines), i + 1 + rng.choice([0, 0, 1, 2, 5])),
                             'HMR %s b%d' % (lines[i].split()[3], 900 + k) + chr(10))
        # an inserted gate may not use a bit before its first measurement
        seen, ok = set(), []
        for l in lines:
            p = l.split()
            if p[0] == 'HMR':
                seen.add(p[2])
            if len(p) >= 3 and p[-2] == 'if' and p[-1] not in seen:
                continue
            ok.append(l)
        lines = ok
        with open(src, 'w') as f:
            f.writelines(lines)
        chain = t % 2
        if chain:
            fanout.run(src, mid)
        st = sink2.run(mid if chain else src, dst)
        for k, v in st.items():
            total.update({k + '.' + a: b for a, b in v.items()})
        with open(dst) as f:
            new = f.readlines()
        nh = sum(1 for l in lines if l.startswith('HMR'))
        for inp in range(2 ** test_fanout.NR):
            for rep in range(6):
                coins = [rng.getrandbits(1) for _ in range(nh)]
                a, b = test_fanout.run(lines, inp, coins), test_fanout.run(new, inp, coins)
                if a != b:
                    print('MISMATCH trial', t, 'input', inp, a, b, st)
                    sys.exit(1)
    print('OK', trials, 'circuits;', dict(total))


if __name__ == '__main__':
    main(*(int(x) for x in sys.argv[1:]))
