"""Test if the specific simultaneous lift can continue from the 22-dimensional prefix."""
from joint import *
import subprocess
import sys


def first(exe):
    check()
    w = json.loads(Path(__file__).with_name("joint.json").read_text())
    b = Bank(13)
    ph = b.cls["ph"]
    pool = ph + b.cls["m1_11"]
    F = [D] + [rx(v, 0) for v in addresses[4:]] + [rx(b.B[17+j], 0) for j in ph[:12]]
    G = F + [apply(F, u) & apply(F, v) for u, v in w["pre"]]
    assert len(G) == rank(G) == 22
    constants = [C, C << 76]
    diffs = []
    for i, j in enumerate(pool):
        h = rx(b.B[17+j], 0)
        packed = 0
        for c in (0, 1):
            s = w["masks"][c] & C
            v = (h ^ w["columns"][c][i]) & C
            assert not (v & ~s) or not ((v ^ C) & ~s)
            packed |= v << (76*c)
        diffs.append(packed)
    for s in w["masks"]:
        assert rank([v & C & ~s for v in G]) == 22
    pure_dim = 55 + 2 - rank(constants + diffs)
    assert pure_dim == 31
    relations = orth([b.S[i] for i in b.mix], 30)
    Q = [rx(apply(b.B, XX(b.R[j] for j in ids(m)) & ((1 << len(b.B))-1)), 0)
         for m in relations]
    U = G + Q + w["masks"]
    assert rank(U) == pure_dim
    # Nine checks for the residual U/G and 46 checks for ambient/U.
    tests = orth(U, 77)
    assert len(tests) == 46
    for v in orth(G, 77):
        if rank(tests + [v]) > len(tests):
            tests.append(v)
    assert len(tests) == 55
    data = [sum(((u & v & z).bit_count() & 1) << i for i, z in enumerate(tests))
            for j, u in enumerate(G) if j for v in G[j+1:]]
    n = int(subprocess.check_output([exe], input=" ".join(map(str, data)), text=True))
    assert n == (1 << 21)-1
    return dict(bank=13, dimension=22, pure_dimension=31,
                supports=[(s & C).bit_count() for s in w["masks"]],
                tested_left_factors=n, new_directions=0)


if __name__ == "__main__":
    print(json.dumps(first(sys.argv[1]), indent=2))
