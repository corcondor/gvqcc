"""Reproduce the winning d=5 chain and certify its cleanup from a 5-AND basis."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess
import b534

HERE = Path(__file__).resolve().parent
F = 0x5FA07E85E85E0785E1E1E1871C719CCC
SEED = [3462195041701725120, 918734389213597440, 1153229952049488450,
        675698299707101190, 6147787814080866976]
ONE = (1 << 64) - 1
X = [sum(((x >> i) & 1) << x for x in range(64)) for i in range(6)]


def span(values):
    rows = [0]
    for value in values:
        rows.extend([row ^ value for row in rows])
    return rows


def search():
    data = ' '.join(map(str, [5] + SEED)) + '\n'
    with TemporaryDirectory() as tmp:
        for name in ['chain', 'sched']:
            exe = Path(tmp) / name
            subprocess.run(['g++', '-std=c++17', '-O3', '-fopenmp',
                            str(HERE / (name + '.cpp')), '-o', str(exe)], check=True)
            data = subprocess.run([str(exe)], input=data, text=True, check=True,
                                  stdout=subprocess.PIPE,
                                  env={**os.environ, 'OMP_NUM_THREADS':'1'}).stdout
            if name == 'chain':
                chains = [list(map(int, line.split())) for line in data.splitlines()]
    schedules = [list(map(int, line.split())) for line in data.splitlines()]
    assert len(chains) == 3 and len(schedules) == 60
    # Pick the successful chain, affine completion and terminal space.
    for row_id, d, m, *terminal in schedules:
        a, b, c, _, kind = chains[row_id][-5:]
        if (a, b, c, m) != (4, 195, 2954, 5047992569):
            continue
        if set(span(terminal)) != set(span([16, 11, 5])):
            continue
        assert kind == 1 and d == 5
        return a, b, c, m
    raise RuntimeError('schedule not found')


def mask6(table):
    def index(w):
        s = (w ^ (w >> 7)) & 127
        s ^= 5 if s & 4 else 0
        return (s & 3) | ((s >> 3) << 2)
    return sum(((table >> index(w)) & 1) << j for j, w in enumerate(b534.W))


def prove():
    # Connect the original 5-product affine-orbit witness to the normalized D.
    d, *orig = map(int, (HERE.parent / "search/d5_source.txt").read_text().split())
    assert d == 5 and orig[:4] == SEED[:4]
    assert orig[4] ^ SEED[4] in span(X + [ONE] + orig[:4])
    for i,gate in enumerate(orig):
        U=span(X+[ONE]+orig[:i])
        assert any((v & w)==gate for v in U if (v & gate)==gate for w in U)
    a, b, c, m = search()
    L = span(X + SEED)
    p = L[a] & L[b]
    q = (p ^ L[m >> 26]) & (L[c & 2047] ^ (ONE if c >> 11 else 0))
    P = SEED + [p, q]
    spec = json.loads((HERE / 'd5plan.json').read_text())
    assert spec['P'] == P
    H = span(P)
    for selector in (0, 1):
        t = selector * ONE
        lifted = X + P + [ONE]
        D = P[4]
        last = D & (t ^ L[(m >> 14) & 2047])
        rows = span(lifted + [last, t])
        for (i, j, k), *_ in spec['steps']:
            assert rows[i] & rows[j] == rows[k]
        expected = 0
        for x in range(64):
            z = ((x & 3) | ((x & ~3) << 1)) ^ (5 * selector)
            expected |= ((F >> z) & 1) << x
        assert rows[spec['output']] == expected
        assert expected == (last ^ q ^ L[m & 2047])
    print('3 chains, 60 terminal schedules. All 128 selector inputs agree.')

    late = b534.GF2()
    for cut, row in b534.T.items():
        if 11034 <= cut < 11978:
            late.extend(cut, row)
    assert len(late.b) == 116
    def free(debt, extras, future=True):
        B = late.copy() if future else b534.GF2()
        B.extend(0, {i:mask6(v) for i, v in enumerate(X + extras)})
        return B.answer(mask6(H[debt])) is not None

    assert not free(33, [H[67], H[11], H[5]], future=False)
    assert free(33, [H[67], H[11], H[5]])
    assert free(16, [H[5], H[11]], future=False)
    assert free(11, []) and not free(5, [])
    M = span(X)
    first = M[1] & M[60]
    second = (first ^ M[2]) & M[10]
    assert free(5, [first, second])
    print('Phase span rank 116. Two recomputations only when b2713=1.')

if __name__ == '__main__':
    prove()
