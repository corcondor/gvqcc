"""Lower bound for the fixed directions and affine-correction space of S9."""
import json
import sys
from pathlib import Path

import numpy as np

from endproducts import MASK, N, basis, parse, put, split


def intersect(space, generators):
    # Space is independent. Track combinations reduced by row elimination.
    B = {}
    for j, x in enumerate(space):
        assert put(B, x, 1 << j)[0]
    C = {}
    out = []
    for x in generators:
        added, match = put(B, x)
        if added or not put(C, match)[0]:
            continue
        v = 0
        while match:
            j = (match & -match).bit_length() - 1
            v ^= space[j]
            match &= match - 1
        out.append(v)
    return out


def closure(start, target):
    U = start
    dims = [len(U)]
    while True:
        squares = (x & y for j, x in enumerate(U) for y in U[:j+1])
        enlarged = intersect(target, squares)
        assert len(basis(U + enlarged)) == len(enlarged)
        if len(enlarged) == len(U):
            return dims
        U = enlarged
        dims.append(len(U))


def check(folder, words, k, certificate):
    path = folder / f"angle_k_{k}.kmb"
    count, F, G = parse(path, words, k, check_prefix=True)
    # With direction-independent controls, every prefix product is invariant.
    assert all((z & MASK) == z >> N for z in F[47:])
    start, _ = split(F[:47])
    U, _ = split(F)
    a, n = len(start), len(U)
    assert n - a + len(G) == count
    assert certificate["direct_sum_certified"]
    assert certificate["ccx"] == count and certificate["terminal"] == len(G)
    import hashlib
    assert certificate["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    forced = start.copy()
    extra = []
    for i, (x, y, _) in enumerate(G):
        full = basis(U + [a & b for a in (x, y) for b in U])
        r = len(full) - n
        assert len(basis([MASK, x, y])) == 3
        if r == 2*n - 5:
            forced.extend((x, y))
        else:
            assert r < 2*n - 5
            extra.append(i)
    forced = basis(forced)
    assert len(basis(U + forced)) == n
    dims = []
    bound = len(G) + len(forced) - a
    if len(forced) < n:
        dims = closure(start, forced)
        if dims[-1] < len(forced):
            bound += 1
    assert bound <= count
    return dict(bank=k, original_ccx=count, terminal=len(G), initial_dim=a,
                control_dim=n, forced_dim=len(forced), nonmaximal_indices=extra,
                closure_dims=dims, ccx_bound=bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    folder = Path(sys.argv[1])
    rec = json.loads(Path(sys.argv[2]).read_text())
    assert [z["bank"] for z in rec] == list(range(15))
    words = np.load(folder / "submission.npz", allow_pickle=False)["angle_words"]
    rs = [check(folder, words, k, z) for k, z in enumerate(rec)]
    print(json.dumps(dict(banks=rs, total=sum(z["ccx_bound"] for z in rs)), indent=2))
