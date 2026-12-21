"""Replay the Bank 3 certificate against the fixed 3127 parent.
Original circuit by Syed Asad Ali. Derived from the corcondor/gvqcc series.
"""
from emit import *
import argparse
import json

ID = [0] + list(range(5, 12)) + list(range(23, 67))
PARENT = "9bbe494b6491fe00d455b576a2d06d47c96641b895e99329c20735c68d14ba24"
NPZ = "8b1867198997834773bc3cbb4736261abec7afba00e1bac6e8efb006d5f038bd"
CHILD = "5e9087b818c2dd6d8d8602baad50ee013d1c050afd87091be652f9b6d6e0e84a"


def compile3(cert):
    G, M, S, R = data(3)
    a, b, c = (x for x in range(16) if not domain(G) >> x & 1)
    assert (a, b, c) == (6, 10, 14)
    assert len(M) == 197 and len(G) == 97
    H = [rx(G[j], 0) for j in ID]
    labels = dict(cert["linear"])
    assert len(labels) == 30 and rank(labels.values()) == 21
    assert len(H) == rank(H) == 52
    pg = Program(3, G)
    for i in range(18):
        pg.mul(*M[i][1:3], f"base{i}")
    W = H[:20]
    vals = [high(t) for t in W]
    for i, (u, v, z) in enumerate(cert["high"]):
        f, g = apply(vals, u), apply(vals, v)
        if i == 11:
            # The first departure from the common kernel.
            g ^= mx[b]
        pg.mul(f, g, f"grow{i}")
        assert rx(f & g, 0) == z
        W.append(z)
        vals.append(f & g)
    assert len(W) == rank(W) == 46
    idle = {y for y in labels
            if not any((rx(t, b) ^ rx(t, 0)) >> y & 1 for t in vals)}
    assert idle == {8, 23, 33, 51, 61, 75}

    def expand(v):
        # Low 77 bits describe all ordinary rows. Next 76 are the b row.
        z = v & ((1 << 77) - 1)
        return high(z) ^ mixmask(b, (z & C) ^ (v >> 77))

    for i, (u, v) in enumerate(cert["bond"]):
        f, g = expand(u), expand(v)
        pg.mul(f, g, f"bridge{i}")
        changed = rx(f & g, b) ^ (rx(f & g, 0) & C)
        idle = {y for y in idle if not (changed >> y & 1)}
        if i == 0:
            assert idle == {51}
    assert not idle and len(pg.head) == 51
    X = G[:]
    for i, (j, h) in enumerate(zip(ID, H)):
        X[j] = high(h) ^ mixmask(b, sum(1 << y for y, r in labels.items() if r >> i & 1))
        express(pg.W, X[j])
    for i in range(50, 74):
        u, v = M[i][4:]
        f, g = apply(X, u), apply(X, v)
        pg.mul(f, g, f"mixed{i}")
        X[i + 17] = f & g
    for i in range(74, 80):
        if i in (75, 76):
            X[i + 17] = 0
        else:
            t = a if i == 74 else c
            pg.selector(t, rx(G[i + 17], t), f"selector{i}")
    assert len(pg.head) == 79
    for i in range(81, len(M)):
        u, v = M[i][4:]
        pg.pay(apply(X, u), apply(X, v), S[i], f"tail{i}")
    Y = [z ^ apply(X, w & ((1 << 97) - 1)) for z, w in zip(pg.delta, R)]
    assert all(not z & (F ^ mx[b]) for z in Y)
    assert Y[1] == Y[19] and not any(v for j, v in enumerate(Y) if j not in (1, 2, 19))
    assert (Y[1].bit_count(), Y[2].bit_count()) == (38, 26)
    assert S[80] == 0x80002
    express(pg.W, Y[2])  # The 0x4 correction has already been synthesized.
    B = bs([z & mx[b] for z in pg.ix])
    assert len(B) == 76
    pg.pay(mx[b], apply(pg.ix, express(B, Y[1])), S[80], "last1")
    return pg.finish()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("output", nargs="?", type=Path, default=Path("replayed"))
    args = parser.parse_args()
    assert sha256(Path("parent/angle_k_3.kmb").read_bytes()).hexdigest() == PARENT
    assert sha256(Path("parent/submission.npz").read_bytes()).hexdigest() == NPZ
    pg = compile3(json.loads(Path("solution3.json").read_text()))
    args.output.mkdir(parents=True, exist_ok=True)
    assert produce(pg, args.output) == 196
    assert sha256((args.output / "angle_k_3.kmb").read_bytes()).hexdigest() == CHILD
