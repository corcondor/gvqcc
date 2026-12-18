"""Follow the 10-stage witness with the 11- and 12-stage joint-label searches."""

from continuation import *
from itertools import combinations
from random import Random
from subprocess import Popen, PIPE
import argparse

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--reuse", action="store_true", help="Use a previously generated p11.out"
)
args = parser.parse_args()
c = json.loads(Path(__file__).with_name("p10.json").read_text())
A = c["A"]
Z = c["Z"]
L = c["L"]
orig = json.load(open("output0.json"))
orig["A"] = A
Path("adjusted.json").write_text(json.dumps(orig))
tr, T0, w, W, Y, U, free, base = data(5)


def inter(A, B):
    return intersection(A, B)


def ker(A, f):
    return [apply(A, i) for i in null([f(t) for t in A])]


def lo(v):
    return sum(((v ^ (v >> (16 * i))) & 1) << (i - 1) for i in range(1, 8))


def quadratic(G):
    return G + [a & b for a, b in combinations(G[1:], 2)]


def highlift(z):
    return z ^ sum(dot(z, r) << (144 + i) for i, r in enumerate(U))


X = 1 << 160
J = [t << 160 for x, y, s0 in w for t in (y, x)]
seq0 = [31, 33, 29, 30, 32, 36, 43, 45, 47, 56, 63, 68, 75, 77, 80, 88, 94]
seq = seq0 + [j for j in range(29, 95) if j not in seq0]
initialD = free + [
    sum((((j + 1) >> i) & 1) << (160 + j) for j in range(7)) for i in range(3)
]
T = [x ^ y for x, y in zip(A, J)]
suf = initialD + [16 * X] + [v for j in seq[26:] for v in T[2 * j : 2 * j + 2]]
basis = free + [col(v[-1], 0) for v in tr[4:6]]
added = unique(basis + inter(ker(unique(suf), lambda x: x >> 160), quadratic(basis)))[
    16:
]
H = orig["V"] + [v for j in seq[:9] for v in A[2 * j : 2 * j + 2]] + added[:1]
s = system(path="adjusted.json", fixed=H)
assert s["L"] == L
E = mat(L, 144)
M = (1 << 144) - 1


def proj(t):
    return apply(E, t & M)


u, v = map(proj, A[2 * 56 : 2 * 56 + 2])
D = null([((u >> i) & 1) | (((v >> i) & 1) << 1) for i in range(34)])
Q = s["Q"]


def pol(u, v):
    return XX(apply(Q[i], v) for i in ids(u))


def val(y, t):
    return (
        s["dc"][y]
        ^ apply(s["cs"][y], t)
        ^ XX(apply(Q[i], t & ((1 << i) - 1)) for i in ids(t))
    )


zs = mat(Z, 144)
P = [[pol(a, b) for b in D] for a in D]
assert len(D) == 32 and all(not val(y, t) for y, t in enumerate(zs))
if __name__ == "__main__":
    with open("p11.in", "w") as f:
        print(32, file=f)
        for row in P:
            print(*row, file=f)
        for y, t in enumerate(zs):
            print(0, *[val(y, t ^ d) for d in D], file=f)

kernel = D
D = initialD
if not args.reuse:
    run("fit", ["3000"], "p11")
lines = [list(map(int, x.split()))[1:] for x in open("p11.out")]
assert len(lines) == 144 and all(lines)
solutions = [[zs[y] ^ apply(kernel, z) for z in q] for y, q in enumerate(lines)]
for y, row in enumerate(solutions):
    assert all(not val(y, z) for z in row)
t = [x ^ y for x, y in zip(A, J)]
order = c["order"][:]
initial = (
    [F]
    + addr
    + [getwords(4)[7 * i + 5] ^ getwords(4)[7 * i + 6] for i in range(5)]
    + [v[-1] for v in tr[:81]]
)


def split(v):
    return col(v, 0) ^ (lo(v) << 160)


prev = list(map(split, initial))
live = prev[:]


def carry1(seq):
    return [v for j in seq for v in t[2 * j : 2 * j + 2]]


for i, j in enumerate(order):
    need = inter(live, D + carry1(seq[i:]))
    live = unique(need + [16 * X] + live)[:97]
    for l, a, b in c["plans"][2 * i : 2 * i + 2]:
        live.append((a & b) & ((1 << 160) - 1))
        prev.append((a & b) & ((1 << 160) - 1))
    # Low terms of the generated directions are zero; exception encoded by proj.
    assert rank(live + carry1([j])) == len(live)
need = inter(live, D + carry1(seq[10:]))
keep = unique(need + [16 * X] + live)[:97]
P = ker(keep, lambda v: (v >> 160) ^ (proj(v) << 7))
U0 = ker(keep, proj)
UQ = mat(orth(U0, 167), 167)
print("stage 11", len(need), len(P), len(U0))
rng = Random(760)


def search(solutions, j):
    u, v = map(proj, carry1([j]))
    if rank([u, v]) < 2:
        return
    Qp = mat(orth([x & M for x in P], 144), 144)
    qbits = 144 - len(P)

    def pair(x):
        return dot(x, u) + 2 * dot(x, v)

    def eq(y, t):
        return (Qp[y] if t & 1 else 0) ^ ((Qp[y] << qbits) if t & 2 else 0)

    for _ in range(4):
        rows = []
        cols = []
        rhs = 0
        start = 0
        for y, options in enumerate(solutions):
            choices = {pair(z): z for z in options}
            rows.append(choices)
            keys = list(choices)
            rng.shuffle(keys)
            if len(keys) == 4:
                h = 0
                ds = [1, 2]
            else:
                h = keys[0]
                ds = [keys[1] ^ h] if len(keys) >= 2 else []
            rhs ^= eq(y, h)
            start ^= h << (2 * y)
            cols.extend([(eq(y, k), k << (2 * y)) for k in ds])
        B = {}
        K = []
        for x, r in cols:
            e, k = add(B, x, r)
            if not e:
                K.append(k)
        e, m = red(B, rhs)
        if e:
            continue
        for r in range(100):
            z = start ^ m ^ apply(K, rng.getrandbits(len(K)))
            Z = mat([row[z >> (2 * y) & 3] for y, row in enumerate(rows)], 34)
            ex = []
            for h in carry1([j]):
                G = highlift(apply(Z, proj(h)))
                assert not red(bs(P), G)[0]
                b = bs([apply(UQ, G & w) for w in P])
                e, k1 = red(b, apply(UQ, h))
                if e:
                    break
                ex.append([j, apply(P, k1) ^ (16 * X), G])
            if len(ex) == 2:
                return dict(
                    order=order + [j], plans=c["plans"] + ex, Z=Z, A=A, L=c["L"]
                )


ans = search(solutions, 63)
assert ans
Path("p11.json").write_text(json.dumps(ans, indent=1))
print("11-stage witness ready")
rng = Random(760)
solver = Popen(["./ter"], stdin=PIPE, stdout=PIPE, text=True)


def find12(i, j):
    hfirst = carry1([i])
    hsecond = carry1([j])
    if rank(prev + hfirst + hsecond) != len(prev) + 4:
        return
    rest = [m for m in seq[10:] if m != i]
    w = keep + hfirst
    need2 = inter(w, D + carry1(rest))
    w = unique(need2 + [16 * X] + w)[:97]
    if len(need2) > 97 or red(bs(w), 16 * X)[0]:
        return
    P2 = ker(w, lambda v: (v >> 160) ^ (proj(v) << 7))
    U2 = ker(w, proj)
    dirs = [proj(x) for x in hfirst + hsecond]
    if rank(dirs) != 4:
        return
    Q1 = mat(orth([v & M for v in P], 144), 144)
    Q2 = mat(orth([v & M for v in P2], 144), 144)
    n = 144 - len(P)
    m = 144 - len(P2)
    rows = [
        {sum(dot(v, u) << k for k, u in enumerate(dirs)): v for v in options}
        for options in solutions
    ]
    col = [
        [
            XX(
                (q << shift)
                for l, (q, shift) in enumerate(
                    [(x, 0), (x, n), (y, n * 2), (y, n * 2 + m)]
                )
                if t >> l & 1
            )
            for t in range(16)
        ]
        for x, y in zip(Q1, Q2)
    ]
    forms = []
    for row in rows:
        full = [(a, b, c) for a, b, c in combinations(row, 3) if a ^ b ^ c in row]
        forms.append(full)
    bad = [h for h, row in enumerate(rows) if not forms[h] and len(row) >= 3]
    baseline = sum(
        2 if forms[h] else min(1, len(row) - 1) for h, row in enumerate(rows)
    )
    size = min(len(bad), 64, n * 2 + m * 2 - baseline + 22)
    print(
        "terms",
        i,
        j,
        "pure",
        len(P),
        len(P2),
        "base",
        baseline,
        "m",
        size,
        "f",
        baseline + size - 2 * (n + m),
        flush=True,
    )
    for cycle in range(2500):
        ex = {v: b for b, v in enumerate(rng.sample(bad, size))}
        rhs = 0
        start = 0
        B = {}
        K = []
        for y, row in enumerate(rows):
            options = list(row)
            if forms[y]:
                a, b, c = rng.choice(forms[y])
                ds = [a ^ b, a ^ c]
            else:
                rng.shuffle(options)
                a = options[0]
                ds = [t ^ a for t in options[1 : 3 if y in ex else 2]]
            start ^= a << (4 * y + 128)
            rhs ^= col[y][a]
            for u, v in enumerate(ds):
                code = (v << (4 * y + 128)) ^ (
                    (1 << (64 * u + ex[y])) if y in ex else 0
                )
                rem, z = add(B, col[y][v], code)
                if not rem:
                    K.append(z)
        err, x = red(B, rhs)
        if err:
            continue
        mask = (1 << 64) - 1
        words = [len(K)]
        for z in [x] + K:
            words.extend([z & mask, z >> 64 & mask])
        print(*words, file=solver.stdin, flush=True)
        answer = int(solver.stdout.readline())
        if answer < 0:
            continue
        code = (start ^ x ^ apply(K, answer)) >> 128
        Z = mat([row[(code >> (4 * y)) & 15] for y, row in enumerate(rows)], 34)
        extra = []
        for h, pp, uu, tag in [(v, P, U0, i) for v in hfirst] + [
            (v, P2, U2, j) for v in hsecond
        ]:
            S1 = mat(orth(uu, 167), 167)
            G = highlift(apply(Z, proj(h)))
            assert not red(bs(pp), G)[0]
            e, r = red(bs([apply(S1, G & t) for t in pp]), apply(S1, h))
            if e:
                break
            extra.append([tag, apply(pp, r) ^ (16 * X), G])
        print("solver", cycle, "gates", len(extra), flush=True)
        if len(extra) == 4:
            return dict(
                order=order + [i, j],
                plans=globals()["c"]["plans"] + extra,
                Z=Z,
                A=A,
                L=globals()["c"]["L"],
            )


if __name__ == "__main__":
    for i, j in [(80, 42), (42, 48), (80, 37), (75, 94)]:
        r = find12(i, j)
        if r:
            Path("p12.json").write_text(json.dumps(r, indent=1))
            break

solver.stdin.close()
assert solver.wait() == 0


# Test whether a 13th output can start with the same one-product rule.
def next_stage():
    plan = json.loads(Path("p12.json").read_text())
    seq12 = plan["order"]
    remain = list(range(29, 95))
    w = list(map(split, initial))
    for i, j in enumerate(seq12):
        required = inter(w, D + carry1(remain))
        w = unique(required + [16 * X] + w)[:97]
        for _, x, y in plan["plans"][2 * i : 2 * i + 2]:
            w.append((x & y) & (X - 1))
        remain.remove(j)
    required = inter(w, D + carry1(remain))
    keep = unique(required + [16 * X])
    assert len(keep) == 97
    pure = ker(keep, lambda v: (v >> 160) ^ (proj(v) << 7))
    labels = unique([proj(t) for t in keep])
    prefix = [proj(t) for t in carry1(seq12)]
    assert rank(prefix + labels) == len(labels) == 6
    assigned = mat(plan["Z"], 144)
    choices = [
        [u for u in row if not any(dot(u ^ assigned[i], r) for r in prefix)]
        for i, row in enumerate(solutions)
    ]
    assert all(choices)
    print(
        "13th stage, live/pure/mixed",
        len(keep),
        len(pure),
        len(labels),
        "remaining",
        len(remain),
    )
    print("Compatible labels per address", sorted(Counter(map(len, choices)).items()))
    # Include all label offsets from live mixed controls.
    space = [t & M for t in pure] + [apply(plan["Z"], v) for v in labels] + [M]
    residual = Counter()
    for j in remain:
        a, b = carry1([j])
        for t in [a, b, a ^ b]:
            d = proj(t)
            g = apply(plan["Z"], d)
            free_bits = [
                1 << i
                for i, row in enumerate(choices)
                if any(dot(v ^ assigned[i], d) for v in row)
            ]
            residual[not red(bs(space + free_bits), g)[0]] += 1
    print(
        "Possible single-control starts among three basis choices",
        residual[True],
        "of",
        sum(residual.values()),
    )


next_stage()
