"""Enumerate affine selector planes and test the first non-pure product."""
import json
from pathlib import Path
import subprocess
import sys
from look import Bank, C, D, addresses, apply, bs, delta, ids, null, rank, red, rx, tr


def initial(bank):
    b = Bank(bank)
    ph = b.cls["ph"]
    cb = next(int(v[3:]) for v in b.cls if v.startswith("m1_"))
    mi = b.cls[f"m1_{cb}"]
    x = next(int(v[1:]) for v in b.cls if v.startswith("s") and len(b.cls[v]) == 3)
    js = b.cls[f"s{x}"]
    assert not b.zn and b.nh == 79 and len(mi) in (22, 23)
    assert len(b.mix) in (116, 117) and len(b.cls["m23"]) == 22
    return b, ph, cb, mi, x, js


def equations(b, mi, x, js):
    """Encode all changes on m1 and all three absolute selector values."""
    vec = [rx(v, x) for v in b.B]
    coeff = [0] * len(vec)
    for j, i in enumerate(mi + js):
        coeff[17+i] = 1 << j
    n = len(mi) + 3
    later = b.cls["m23"]
    for j, i in enumerate(later):
        coeff[17+i] = 1 << (n+j)
    for i in later + js:
        vec[17+i] = 0
    for j, i in enumerate(later):
        assert all(not (apply(coeff, v) >> (n+j)) for v in b.uv[i])
    masks = [b.S[i] for i in mi + js + later + b.mix]
    assert rank(masks) == rank([b.S[i] for i in b.mix]) == 23
    sel = []
    for i in range(30):
        if rank([v & ((1 << (i+1))-1) for v in masks]) > len(sel):
            sel.append(i)
    text = [f"{n} {len(later)} {len(b.mix)} {len(sel)} 76"]
    for i in later + b.mix:
        text.append(" ".join(str(apply(coeff, v)) for v in b.uv[i]))
    for bit in sel:
        r = sum(((v >> bit) & 1) << j for j, v in enumerate(masks))
        text.append(" ".join(str((r >> j) & ((1 << 64)-1)) for j in (0, 64, 128)))
    words = tr(vec, 76)
    for y, word in enumerate(words):
        residual = b.Y[16*y+x]
        for j in ids(word >> 17):
            residual ^= b.S[j]
        for j in range(17):
            if (word >> j) & 1:
                residual ^= sum(((mask >> j) & 1) << t for t, mask in enumerate(b.R))
        assert not red(bs(masks), residual)[0]
        base = sum(((residual >> v) & 1) << i for i, v in enumerate(sel))
        flags = [str((word & v).bit_count() & 1) for i in later + b.mix for v in b.uv[i]]
        text.append(f"{y} {base} " + " ".join(flags))
    return "\n".join(text) + "\n", words


def enumerate_rows(exe, b, mi, x, js):
    text, words = equations(b, mi, x, js)
    raw = subprocess.check_output([exe], text=True, input=text)
    rows = []
    for y, line in enumerate(raw.splitlines()):
        r, n, *solutions = map(int, line.split())
        assert r == y and n == len(set(solutions)) == len(solutions) > 0
        for sol in solutions:
            value = words[y]
            for i in ids(sol):
                value ^= 1 << (17 + (mi + js)[i])
            for j in b.cls["m23"] + b.mix:
                u, v = b.uv[j]
                value ^= (((u & value).bit_count() & (v & value).bit_count()) & 1) << (17+j)
            target = b.Y[16*y+x]
            assert target == sum(((value & z).bit_count() & 1) << i for i, z in enumerate(b.R))
        rows.append(sorted(solutions))
    assert len(rows) == 76
    return rows


def first(b, ph, cb, mi):
    F = [D] + [rx(v, 0) for v in addresses[4:]] + [rx(b.B[17+i], 0) for i in ph]
    V = [rx(b.B[17+i], 0) for i in mi]
    L = [(v ^ rx(b.B[17+i], cb)) & C for i, v in zip(mi, V)]
    assert rank(F + V) == 55 and rank(L + [C]) == len(mi) + 1
    # Normalize controls to have cb differences 0 and 1.
    z, = null([C] + L + [v & C for v in F[1:]])
    c = (z >> 1) & ((1 << len(mi))-1)
    assert c
    h = apply(F[1:], z >> (1+len(mi)))
    target = apply(V, c)
    W = [v & h for v in F] + F
    r, m = red(bs(W), target)
    assert not r
    K = null(W)
    possible = set()
    for i in range(1 << len(K)):
        g = apply(F, (m ^ apply(K, i)) & ((1 << len(F))-1))
        # Free low offsets on the two controls and on the product.
        possible.update(apply([h, g, C], j) & C for j in range(8))
    return c, possible


def check(k, exe):
    b, ph, cb, mi, x, js = initial(k)
    rows = enumerate_rows(exe, b, mi, x, js)
    c, possible = first(b, ph, cb, mi)
    cases = []
    for t in range(1, 8):
        for u in (0, 1):
            yy = [[a for a in xs if (((a >> len(mi)) & t).bit_count() & 1) == u] for xs in rows]
            missing = [y for y, xs in enumerate(yy) if not xs]
            loss, s, miss = min(
                (len(m), w, m) for w in sorted(possible)
                for m in [[y for y, xs in enumerate(yy)
                           if not any(((a & c).bit_count() & 1) == ((w >> y) & 1) for a in xs)]])
            assert loss > 0
            cases.append(dict(t=t, offset=u, no_solution=missing,
                              best_first_mask=hex(s), first_missing=miss))
    return dict(bank=k, cb=cb, x=x, dimension=8+len(ph), row_solutions=sum(map(len, rows)),
                first_masks=len(possible), row_feasible=sum(not p["no_solution"] for p in cases),
                least_missing=min(len(p["first_missing"]) for p in cases), planes=cases)


if __name__ == "__main__":
    print(json.dumps([check(k, sys.argv[1]) for k in (9, 10, 13, 14)], indent=2))
