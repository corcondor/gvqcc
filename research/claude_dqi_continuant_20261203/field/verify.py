"""Independent verifier for the AND-DAG JSON files.

Shares no code with the builders: own JSON parsing, own bit-sliced GF(2^12) /
GF(2^24) reference arithmetic (schoolbook, reduction mod x^12+x^6+x^4+x+1),
numpy uint64 words (64 samples per word).

  python verify.py <file.json> [...]      (operation and W are read from the file)
"""
import json
import sys

import numpy as np

MOD = 0x1053
U64 = np.uint64
ALL = np.uint64(0xFFFFFFFFFFFFFFFF)


def parse(path):
    with open(path) as f:
        d = json.load(f)
    nin = d["n_inputs"]

    def form(terms):
        const, ws = 0, []
        for t in terms:
            if t == "1":
                const ^= 1
            elif t[0] == "x":
                ws.append(int(t[1:]))
            elif t[0] == "g":
                ws.append(nin + int(t[1:]))
            else:
                raise ValueError(t)
        return const, ws

    gates = [(form(a), form(b)) for a, b in d["gates"]]
    outs = [form(o) for o in d["outputs"]]
    for k, (a, b) in enumerate(gates):
        for _, ws in (a, b):
            assert all(w < nin + k for w in ws), "gate uses a later wire"
    return d, nin, gates, outs


def run(nin, gates, outs, inwords):
    nw = inwords[0].shape[0]
    vals = list(inwords)

    def ev(f):
        const, ws = f
        acc = np.full(nw, ALL if const else 0, dtype=U64)
        for w in ws:
            acc ^= vals[w]
        return acc

    for a, b in gates:
        vals.append(ev(a) & ev(b))
    return [ev(o) for o in outs]


# ---------- reference arithmetic (bit-sliced) ----------
def red_table():
    tab = []
    for k in range(23):
        v = 1 << k
        for d in range(22, 11, -1):
            if (v >> d) & 1:
                v ^= MOD << (d - 12)
        tab.append(v)
    return tab


RED = red_table()


def m12(a, b):
    nw = a[0].shape[0]
    p = [np.zeros(nw, dtype=U64) for _ in range(23)]
    for i in range(12):
        for j in range(12):
            p[i + j] ^= a[i] & b[j]
    r = [np.zeros(nw, dtype=U64) for _ in range(12)]
    for k in range(23):
        for o in range(12):
            if (RED[k] >> o) & 1:
                r[o] ^= p[k]
    return r


def const12(c, nw):
    return [np.full(nw, ALL if (c >> i) & 1 else 0, dtype=U64) for i in range(12)]


def add(a, b):
    return [x ^ y for x, y in zip(a, b)]


def m24(a, b, p, q):
    nw = a[0].shape[0]
    a0, a1, b0, b1 = a[:12], a[12:], b[:12], b[12:]
    t11 = m12(a1, b1)
    c0 = add(m12(a0, b0), m12(const12(q, nw), t11))
    c1 = add(add(m12(a0, b1), m12(a1, b0)), m12(const12(p, nw), t11))
    return c0 + c1


def nonzero(a):
    acc = np.zeros(a[0].shape[0], dtype=U64)
    for x in a:
        acc |= x
    return acc


def pack(values, nbits):
    n = len(values)
    nw = (n + 63) // 64
    v = np.zeros(nw * 64, dtype=np.uint64)
    v[:n] = np.asarray(values, dtype=np.uint64)
    out = []
    for i in range(nbits):
        bits = ((v >> np.uint64(i)) & np.uint64(1)).astype(np.uint8)
        out.append(np.packbits(bits, bitorder="little").view(np.uint64).copy())
    return out


def all_equal(x, y):
    return all(np.array_equal(i, j) for i, j in zip(x, y))


def samples24(rng, count):
    special = [0, 1, 0x1000, 0xFFFFFF, 0xFFF, 0xFFF000, 0x001001]
    special += [1 << i for i in range(24)]
    special += list(range(4096))                # elements of GF(4096)
    special += [x << 12 for x in range(4096)]   # pure X-coefficient
    rnd = rng.integers(0, 1 << 24, size=count, dtype=np.uint64).tolist()
    return special + rnd


def check_unary(d, nin, gates, outs, op, p, q, rng):
    if op == "inv12":
        xs = np.arange(4096, dtype=np.uint64)
        z = pack(xs, 12)
        y = run(nin, gates, outs, z)
        nz = nonzero(z)
        prod = m12(z, y)
        want = [nz] + [np.zeros_like(nz)] * 11
        ok = all_equal(prod, want) and all(not np.any(v & ~nz) for v in y)
        return ok, "all 4096 inputs"
    if op == "inv24":
        xs = samples24(rng, 150000)
        z = pack(xs, 24)
        y = run(nin, gates, outs, z)
        nz = nonzero(z)
        prod = m24(z, y, p, q)
        want = [nz] + [np.zeros_like(nz)] * 23
        ok = all_equal(prod, want) and all(not np.any(v & ~nz) for v in y)
        return ok, "%d inputs (specials + 150000 random)" % len(xs)
    raise ValueError(op)


def check_binary(d, nin, gates, outs, op, p, q, rng):
    if op == "mul12":
        total = 1 << 24
        chunk = 1 << 20
        ok = True
        for start in range(0, total, chunk):
            s = np.arange(start, start + chunk, dtype=np.uint64)
            w = pack(s, 24)
            a, b = w[:12], w[12:]
            c = run(nin, gates, outs, a + b)
            ok &= all_equal(c, m12(a, b))
        return ok, "all 2^24 input pairs"
    xs = samples24(rng, 150000)
    ys = list(xs)
    rng.shuffle(ys)
    # extra special pairs: x = y, y = 0, y = 1, x = 0
    sp = [0, 1, 2, 0x1000, 0xFFF, 0xFFFFFF] + rng.integers(0, 1 << 24, size=250, dtype=np.uint64).tolist()
    for u in sp:
        for v in (0, 1, u, 0x1000, 0xFFF):
            xs.append(u)
            ys.append(v)
            xs.append(v)
            ys.append(u)
    u, v = pack(xs, 24), pack(ys, 24)
    c = run(nin, gates, outs, u + v)
    if op == "mul24":
        return all_equal(c, m24(u, v, p, q)), "%d input pairs" % len(xs)
    if op == "div24":
        nz = nonzero(v)
        lhs = m24(v, c, p, q)
        ok = all_equal(lhs, [x & nz for x in u]) and all(not np.any(o & ~nz) for o in c)
        return ok, "%d input pairs (A*V = U for V != 0, A = 0 for V = 0)" % len(xs)
    raise ValueError(op)


def verify(path, seed=12345):
    d, nin, gates, outs = parse(path)
    op = d["op"]
    p, q = d.get("W_p", 0), d.get("W_q", 0)
    rng = np.random.default_rng(seed)
    assert len(gates) == d["and_count"]
    if op in ("inv12", "inv24"):
        ok, what = check_unary(d, nin, gates, outs, op, p, q, rng)
    else:
        ok, what = check_binary(d, nin, gates, outs, op, p, q, rng)
    return ok, what, len(gates)


if __name__ == "__main__":
    bad = 0
    for path in sys.argv[1:]:
        ok, what, n = verify(path)
        bad += not ok
        print("%-60s ANDs=%-4d %s  [%s]" % (path.split("/")[-1].split("\\")[-1], n, "OK" if ok else "FAIL", what),
              flush=True)
    sys.exit(1 if bad else 0)
