
import subprocess, time
from inner import *
COVER_ISD = r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch\cover_isd.exe"
COVER = r"C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\e50bbe87-8bbf-4869-9beb-a9c3cd6d0a7d\scratch\cover.exe"
def f4(x): return ' '.join(f'{(x >> (64 * i)) & ((1 << 64) - 1):x}' for i in range(4))
def factor(U, T, A, seed, nr=227, rows=None):
    t0 = time.time()
    sched = [
        (COVER_ISD, "200", "7", "600"),
        (COVER_ISD, "400", "8", "1000"),
        (COVER_ISD, "800", "8", "1500"),
        (COVER_ISD, "1200", "9", "2000"),
        (COVER, "1200", "8", "24"),
        (COVER_ISD, "2400", "9", "3000"),
    ]
    for off, (exe, a1, a2, a3) in enumerate(sched):
        inp = f'{nr} {len(U)} {len(T)} {len(A)} {seed + off * 997}\n' + '\n'.join(map(f4, U + T + A)) + '\n'
        p = subprocess.run([exe, a1, a2, a3], input=inp, text=True, capture_output=True)
        if p.returncode == 0:
            r = [int(t, 16) for t in p.stdout.split()]
            a = sum(w << (64 * i) for i, w in enumerate(r[:4]))
            b = sum(w << (64 * i) for i, w in enumerate(r[4:]))
            assert not red(bs(U), a)[0] and not red(bs(U), b)[0]
            assert red(bs(A), a & b)[0] and not red(bs(T), a & b)[0]
            nm = "isd" if exe == COVER_ISD else "cov"
            print(f"  B0-3B U={len(U)} T={len(T)} A={len(A)} ({time.time()-t0:.2f}s) {nm}({off})", flush=True)
            return a, b
    raise RuntimeError(f"cover_isd failed at U={len(U)} T={len(T)} A={len(A)} nr={nr}")
