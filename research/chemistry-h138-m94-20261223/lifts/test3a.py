"""Differential and direct equation tests for the Stage 3A solver.

Reference and optimized programs are compiled in a temporary directory. The
reference changes only its mask order to match the batched traversal.
"""
import argparse
import os
from pathlib import Path
import random
import subprocess
import tempfile
import time


def generate(k3, k2, nt, ne, trials, want, seed):
    rng = random.Random(seed)
    count = k3*k2 + k2 + k3 + (nt+1)*(3+k3+k2+nt+1)
    lines = [f"{k3} {k2} {nt} {want} {trials} {seed:x}"]
    for _ in range(count):
        v = rng.getrandbits(ne)
        lines.append(f"{v & ((1<<64)-1):x} {v>>64:x}")
    return ('\n'.join(lines)+'\n').encode()


def subset_xor(vectors, m):
    z = 0
    while m:
        bit = m & -m
        z ^= vectors[bit.bit_length()-1]
        m ^= bit
    return z


def verify(data, out):
    """Check the original bilinear equation and independence of all targets."""
    f = iter(data.split())
    k3, k2, nt, want, _, _ = (int(next(f), base) for base in [10]*5+[16])

    def word():
        return int(next(f), 16) ^ (int(next(f), 16) << 64)

    p32 = [[word() for _ in range(k3)] for _ in range(k2)]
    p12 = [word() for _ in range(k2)]
    p31 = [word() for _ in range(k3)]
    target = [(word(), word(), [word() for _ in range(k3)], word(),
               [word() for _ in range(k2)], [word() for _ in range(nt+1)])
              for _ in range(nt+1)]
    assert next(f, None) is None
    basis = {}
    for line in out.splitlines():
        tm, d1, bm, lo, hi = [int(v, 16) for v in line.split()]
        sm = lo ^ (hi << 64)
        c1, am = divmod(sm, 1 << k3)
        assert d1 in (0, 1) and c1 in (0, 1)
        assert 0 <= bm < 1 << k2 and 0 <= tm < 1 << nt
        full = tm | (1 << nt)
        while full and full.bit_length() in basis:
            full ^= basis[full.bit_length()]
        assert full, "dependent target"
        basis[full.bit_length()] = full

        z = d1 * subset_xor(p31, am) ^ c1 * subset_xor(p12, bm)
        for i in range(k2):
            if bm >> i & 1:
                z ^= subset_xor(p32[i], am)
        support = 1 | (tm << 1)
        for q, (th, a1, p3b, p1b, a2, ab) in enumerate(target):
            if (support >> q) & 1:
                z ^= th ^ (d1*a1) ^ subset_xor(p3b, am) ^ (c1*p1b)
                z ^= subset_xor(a2, bm) ^ subset_xor(ab, support)
        assert z == 0, "nonzero residual"
    assert len(basis) <= want
    return len(basis)


def run(exe, data, threads=1):
    env = {**os.environ, "OMP_NUM_THREADS": str(threads), "OMP_DYNAMIC": "FALSE"}
    return subprocess.check_output([exe], input=data, env=env)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", type=Path, default=here/"solve_3a_alg.c")
    parser.add_argument("--source", type=Path, default=here.parent/"dual"/"solve_3a_alg.c")
    parser.add_argument("--bench", type=Path, help="optional Stage 3A input")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        ref_src = Path(tmp)/"ref.c"
        ref_exe = Path(tmp)/"ref"
        fast_exe = Path(tmp)/"fast"
        needle = "int i = (int)(splitmix64(&rng) % (uint64_t)nK2);"
        ref = args.reference.read_text()
        assert ref.count(needle) == 1
        ref_src.write_text(ref.replace(needle, needle + """
#ifdef __AVX512F__
                if (M <= 63 && nK2 >= 21) i = __builtin_ctzll(it % RETARGET);
#endif"""))
        for src, exe in ((ref_src, ref_exe), (args.source, fast_exe)):
            subprocess.run([os.getenv("CC", "gcc"), "-O3", "-march=native",
                            "-fopenmp", "-fno-strict-aliasing", src, "-o", exe], check=True)
        total = 0
        for i in range(24):
            k3 = [45,55,57,58,59,60,61,62,63,70,80,43][i%12]
            k2 = [56,55,53,42,21,14][(i//2)%6]
            data = generate(k3, k2, 8, k3+11, 16000000, 8, 779944+i)
            expected = run(ref_exe, data)
            got = run(fast_exe, data)
            assert expected == got, (i, k3, k2, got, expected)
            assert verify(data, got) == 8
            total += 8
        print(f"PASS 24 systems, {total} independent hits matched and verified")
        data = generate(59, 56, 8, 71, 16000000, 8, 998866)
        assert verify(data, run(fast_exe, data, threads=3)) == 8
        print("PASS 3-thread run, 8 independent hits verified")
        if args.bench:
            data = args.bench.read_bytes()
            outputs = []
            for title, exe in [("baseline", ref_exe), ("optimized", fast_exe)]:
                start = time.monotonic()
                out = run(exe, data)
                dt = time.monotonic()-start
                print(f"{title} {dt:.3f}s wall, 1 thread, {verify(data, out)} hits")
                outputs.append(out)
            assert outputs[0] == outputs[1]


if __name__ == "__main__":
    main()
