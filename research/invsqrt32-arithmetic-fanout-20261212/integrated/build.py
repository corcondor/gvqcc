"""Modified 36Q inverse square root. Original builder Syed Asad Ali. See NOTICE."""

import hashlib
import json
from pathlib import Path

import kickmix as km
from rare4 import transform


def parity(w, p):
    return [("X q%d" % p if i == 36 else "CX q%d q%d" % (i, p)) for i in w if i != p]


def basis(a, b, func):
    p = next(i for i in a if i != 36)
    x = parity(a, p)
    bb = set(b)
    if p in bb:
        bb ^= set(a)
        bb.add(p)
    q = next(i for i in sorted(bb) if i not in [p, 36])
    x += parity(sorted(bb), q)
    return x + [func(p, q)] + x[::-1]


def cc(a, b, t):
    return basis(a, b, lambda p, q: f"CCX q{p} q{q} q{t}")


def cz(a, b, m):
    return basis(a, b, lambda p, q: f"CZ q{p} q{q} if b{m}")


def lin(w, m):
    return [("NEG" if j == 36 else f"Z q{j}") + f" if b{m}" for j in w]


def filter255(L):
    f = json.loads(Path("filters.json").read_text())
    a, b, c, x, d, y, e, h = f["forward"]
    ra, rb, rc = f["reverse"]
    g = (
        cc(a, b, 20)
        + parity(c, 20)
        + ["CCX q19 q20 q18", "HMR q19 b470", "HMR q20 b471"]
        + cz(a, b, 471)
        + lin(c, 471)
    )
    g += (
        cc(x, d, 19)
        + cc(y, e, 19)
        + parity(h, 19)
        + ["CCX q18 q19 q20", "Z q20 if b291", "HMR q19 b473"]
        + cz(x, d, 473)
        + cz(y, e, 473)
        + lin(h, 473)
    )
    assert (
        L[9137] == "CX q16 q2"
        and L[9664] == "HMR q18 b474"
        and L[10733] == "CZ q18 q15 if b474"
        and L[10782] == "CCZ q18 q31 q16 if b474"
    )
    p = [("Z q18" if j == 36 else f"CZ q18 q{j}") + " if b474" for j in rc]
    r = basis(ra, rb, lambda i, j: f"CCZ q18 q{i} q{j} if b474")
    return L[:9137] + g + L[9664:10733] + p + L[10734:10782] + r + L[10783:]


def emit(l, name):
    km.Circuit("\n".join(l) + "\n").to_file(name, format="kmb")
    print(name, hashlib.sha256(Path(name).read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    assert (
        hashlib.sha256(Path("parent.kmb").read_bytes()).hexdigest()
        == "f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"
    )
    l = str(km.Circuit.from_file("parent.kmb")).splitlines()
    m = filter255(l)
    emit(m, "selector.kmb")
    emit(transform(m), "invsqrt.kmb")
