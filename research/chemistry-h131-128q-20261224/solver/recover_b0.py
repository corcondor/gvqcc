"""Generalized terminal phase recovery for ANGLE Bank 0 (1D/2D/3D flags via cover_isd)."""
import json, sys
from pathlib import Path
from factor import factor
from inner import add, apply, bs, null, red, rank
from terminal7 import decompose

cut_path = Path(sys.argv[1])
cert_path = Path(sys.argv[2])
out_path = Path(sys.argv[3])

L, W, P, x, y, z = json.loads(cut_path.read_text())
Y, _, start, _, flags = decompose(L, P, x, y, z)
assert flags in ([1, 2, 3], [2, 3], [1, 3], [3]), f"unsupported flags={flags}"
F = [apply(L, m) for m in Y[:start]]
R = [apply(L, m) for m in Y[start:]]
Q = bs([a & b for j, a in enumerate(F) for b in F[:j + 1]])
cert = json.loads(cert_path.read_text())
rows = [{int(k): int(v) for k, v in d.items()} for d in cert['rows']]
fibers = [sum(1 << a for a in row.values()) for row in rows]
assert sum(fibers) == F[0]

def remainder(basis, value):
    for i in sorted(basis, reverse=True):
        if value >> i & 1:
            value ^= basis[i][0]
    return value

BF = bs(F)
select = [j for j, g in enumerate(fibers) if g & x]
X = [fibers[j] & x for j in select]
U = []; lifts = []; taken = {}
for hi in null([remainder(BF, g) for g in fibers]):
    full = apply(fibers, hi)
    r, coeff = red(BF, full)
    assert not r
    reduced = sum(((hi >> j) & 1) << i for i, j in enumerate(select))
    if add(taken, reduced)[0]:
        U.append(reduced)
        lifts.append(coeff)
assert rank(U) == len(U)
B = {j: (v, 0) for j, (v, _) in Q.items()}
for j, g in enumerate(X):
    add(B, g, 1 << j)
assert rank([r for r, _ in Q.values()] + R) == len(Q) + len(R)
print(f"flags={flags} start={start}/{len(L)} Q_rank={len(Q)} B_rank={len(B)} U_dim={len(U)} active_fibers={len(X)}", flush=True)

def wire(u):
    rem, coeff = red(bs(U), u)
    assert not rem
    return apply(lifts, coeff)

k_len = len(flags)
key_start = 1 << (k_len - 1)
key_end = 1 << k_len
hits = {}
for key in range(key_start, key_end):
    target = apply(R, key)
    rem, v = red(B, target)
    assert not rem and not red(Q, target ^ apply(X, v))[0]
    assert red(bs(U), v)[0]
    a, b = factor(U, U + [v], U, 790310 + key, nr=len(X))
    h, k = wire(a), wire(b)
    assert not red(Q, target ^ (x & apply(F, h) & apply(F, k)))[0]
    hits[str(key)] = [h, k]
    print(f"  key={key} support={v.bit_count()} prod_pop={(a & b).bit_count()}", flush=True)
out_path.write_text(json.dumps(hits))
print("saved", out_path, flush=True)
