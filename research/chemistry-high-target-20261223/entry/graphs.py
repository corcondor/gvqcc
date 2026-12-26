"""Check exceptional-column truth witnesses. No circuit or cost is claimed."""
import json
from pathlib import Path
from look import Bank, C, D, M, addresses, apply, bs, delta, high, ids, mx, null, rank, red, rx

def project(v):
    """The 76 rows modulo the all-one vector."""
    return (v & C) ^ (C if v & 1 else 0)

def check(case):
    k, cb, z = case["bank"], case["cb"], case["z"]
    b = Bank(k)
    e = mx(cb)
    pool = b.cls["ph"] + b.cls[f"m1_{cb}"]
    assert sorted(pool) == list(range(6, 50))
    assert b.cls["ph"][:12] == list(range(6, 18))
    assert len(b.zn) == 2 and len(b.mix) == 121 and b.nh == 78
    assert set(map(int, case["lift_mask"])) == set(pool)
    wires = b.B[:]
    for i in pool:
        col = case["lift_mask"][str(i)]
        assert (col & C) == col
        wires[i+17] = (wires[i+17] & ~e) ^ (high(col) & e)
    # The first 6 low and first 12 high products are already available.
    assert b.B[:35] == wires[:35]
    for i in range(18):
        a, d = b.uv[i]
        assert (apply(wires[:17+i], a) & apply(wires[:17+i], d)) == wires[17+i]

    # Abstract graph of the 44 high products, modulo pure low functions.
    H = [D] + [rx(v, 0) for v in addresses[4:]] + [rx(wires[17+i], 0) for i in pool]
    L = [0]*8 + [project(rx(wires[17+i], cb) ^ rx(wires[17+i], 0)) for i in pool]
    assert rank(H) == 52
    for i in pool:
        assert not (wires[i+17] ^ high(rx(wires[17+i], 0))) & ~e
    K = [project(apply(H, m)) for m in null(L)]
    intersection = rank(L) + rank(K) - rank(L + K)
    # A seed is h(y) times (g(y) XOR [x=cb]), modulo low functions.
    U = H[:20]
    generated = wires[:35]
    graph = bs(wires[:67])
    for a, d in case.get("seeds", []):
        h, g = high(apply(U,a)), high(apply(U,d)) ^ e
        assert not red(bs(generated),h)[0] and not red(bs(generated),g)[0]
        assert not red(graph,h & g)[0]
        assert red(bs(generated),h & g)[0]
        generated.append(h & g)

    # Grant the requested high graph and recompute every subsequent product.
    for i in range(50, b.nh):
        a, d = b.uv[i]
        wires[17+i] = apply(wires[:17+i], a) & apply(wires[:17+i], d)
    out = wires[:]
    for i in range(b.nh, len(b.uv)):
        a, d = b.uv[i]
        out.append(0 if i in b.zn else apply(wires,a) & apply(wires,d))
    u = apply(wires, case["control1"])
    v = apply(wires, case["control2"])
    assert v == e
    residual = u & v
    assert residual
    for j, target in enumerate(delta(k)):
        assert target == apply(out,b.R[j]) ^ (residual if z >> j & 1 else 0)
    return dict(bank=k, column=cb, direction=hex(z), truth_bits=1219*30,
                rank_H=rank(H), rank_L=rank(L), kernel_dim=len(K),
                intersection=intersection, seeds=len(case.get("seeds",[])),
                high_products_missing=44-12-len(case.get("seeds",[])))

if __name__ == "__main__":
    cases = json.loads(Path(__file__).with_name("graphs.json").read_text())
    print(json.dumps([check(case) for case in cases], indent=2))
