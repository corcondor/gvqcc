"""Check a simultaneous two-column lift. No claim of a synthesized circuit."""
from pathlib import Path
import json
from look import Bank, C, D, M, addresses, apply, bs, delta, high, ids, mx, rank, red, rx, orth, XX


def check():
    w = json.loads(Path(__file__).with_name("joint.json").read_text())
    b = Bank(13)
    ph = b.cls["ph"]
    pool = ph + b.cls["m1_11"]
    assert len(ph) == 25 and len(pool) == 47
    assert b.cls["s13"] == [74, 76, 77] and b.cls["s6"] == [75]
    assert b.cls["m23"] == list(range(53, 74)) + [78]
    assert len(b.mix) == 117 and not b.zn
    G = b.B.copy()
    for x, col in zip([11, 13], w["columns"]):
        for j, value in zip(pool, col, strict=True):
            G[17+j] = (G[17+j] & ~mx(x)) ^ (high(value) & mx(x))
            assert rx(G[17+j], x) == value
    # First six low products and twelve high products are already attainable.
    prefix = G[:17+18]
    assert prefix == b.B[:17+18]
    for j in range(18):
        u, v = b.uv[j]
        assert apply(prefix[:17+j], u) & apply(prefix[:17+j], v) == prefix[17+j]
    F = [D] + [rx(v, 0) for v in addresses[4:]] + [rx(G[17+j], 0) for j in ph[:12]]
    assert len(F) == rank(F) == 20
    added = []
    space = bs(G[:17+53])
    for a, d in w["pre"]:
        p, q = high(apply(F, a)), high(apply(F, d))
        assert not red(bs(prefix), p)[0] and not red(bs(prefix), q)[0]
        assert red(bs(prefix), p & q)[0] and not red(space, p & q)[0]
        prefix.append(p & q)
        added.append(rx(p & q, 0))
    # These pure directions are assumed here. The rank check quantifies the gap.
    relations = orth([b.S[i] for i in b.mix], 30)
    Q = [rx(apply(b.B, XX(b.R[j] for j in ids(m)) & ((1 << len(b.B))-1)), 0)
         for m in relations]
    U = F + Q + w["masks"] + added
    assert len(Q) == 7 and len(U) == rank(U) == 31
    assert all(not red(space, high(v))[0] for v in U)
    granted = prefix + [high(v) for v in Q + w["masks"]]
    assert rank(granted) == rank(prefix) + 9
    new = []
    for x, s, f in zip([11, 13], w["masks"], w["factors"], strict=True):
        p, q = high(s), high(apply(U, f)) ^ mx(x)
        assert not red(bs(granted), p)[0] and not red(bs(granted), q)[0]
        assert not red(space, p & q)[0]
        new.append(p & q)
    assert rank(granted + new) == rank(granted) + 2
    assert len(space) - rank(granted + new) == 22

    # Given the full 47-product lift, recompute all remaining products.
    for j in range(53, 74):
        u, v = b.uv[j]
        G[17+j] = apply(G[:17+j], u) & apply(G[:17+j], v)
    for j, x, y in [(74, 13, w["labels"][0]), (75, 6, rx(b.B[17+75], 6)),
                    (76, 13, w["labels"][1])]:
        head = G[:17+j]
        r, u = red(bs([rx(v, x) for v in head]), y)
        z, v = red(bs(head), mx(x))
        assert not r and not z
        G[17+j] = apply(head, u) & apply(head, v)
        assert G[17+j] == (high(y) & mx(x))
    G[17+77] = 0
    u, v = b.uv[78]
    G[17+78] = apply(G[:17+78], u) & apply(G[:17+78], v)
    out = G + [apply(G, b.uv[j][0]) & apply(G, b.uv[j][1]) for j in b.mix]
    for mask, desired in zip(b.R, delta(13), strict=True):
        assert apply(out, mask) == desired
    return dict(bank=13, columns=[11, 13], truth_bits=1219*30, selectors_13=2,
                high_products=47, built_from_inputs=14, assumed_pure=9,
                conditional_seeds=2, remaining_after_seeds=22, subsequent_products=142,
                complete_circuit=False)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
