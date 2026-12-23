
import subprocess
from inner import *
COVER = r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch\cover.exe"
TIGHT = r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch\tight.exe"
def factor(U, T, A, seed, nr=223, rows=None):
    def f4(x): return ' '.join(f'{(x >> (64 * i)) & ((1 << 64) - 1):x}' for i in range(4))
    for off in range(12):
        inp = f'{nr} {len(U)} {len(T)} {len(A)} {seed + off * 97}\n' + '\n'.join(map(f4, U + T + A)) + '\n'
        p = subprocess.run([COVER], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            a = sum(w << (64 * i) for i, w in enumerate(r[:4]))
            b = sum(w << (64 * i) for i, w in enumerate(r[4:]))
            assert not red(bs(U), a)[0] and not red(bs(U), b)[0]
            assert red(bs(A), a & b)[0] and not red(bs(T), a & b)[0]
            return a, b
    if rows is not None:
        import core
        for i, (ca, cb, cc, ka, kb, kc, free, patch) in enumerate(core.candidate(U, T, A, seed, rows)):
            inp = f'{len(ka)} {len(kb)} {len(kc)} {len(A)} {seed * 200 + i}\n' + '\n'.join(map(f4, [ca, cb, cc, free, patch] + ka + kb + kc + A)) + '\n'
            p = subprocess.run([TIGHT], input=inp, text=True, capture_output=True)
            if p.returncode == 0:
                r = [int(t, 16) for t in p.stdout.split()]
                a = sum(w << (64 * i) for i, w in enumerate(r[:4]))
                b = sum(w << (64 * i) for i, w in enumerate(r[4:]))
                return a, b
    raise RuntimeError(f"cover+tight failed at U={len(U)} T={len(T)} A={len(A)}")
