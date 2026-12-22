def factorint(n):
    f={}; d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f

"""Class group of discriminant D<0 via reduced binary quadratic forms (Buell/Cohen composition)."""
from math import gcd, isqrt
from collections import Counter
import random

def xgcd(a, b):
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b:
        q = a // b
        a, b = b, a - q * b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return a, x0, y0

def reduce(f):
    a, b, c = f
    while True:
        if c < a:
            a, b, c = c, -b, a
        if not (-a < b <= a):
            k = (a - b) // (2 * a)          # b+2ak in (-a,a]
            c = c + k * b + k * k * a
            b = b + 2 * a * k
            continue
        if c < a: continue
        if a == c and b < 0: b = -b
        return (a, b, c)

def compose(f1, f2, D):
    a1, b1, c1 = f1; a2, b2, c2 = f2
    s = (b1 + b2) // 2
    # e = gcd(a1,a2,s) = x a1 + y a2 + z s
    d1, u, v = xgcd(a1, a2)
    e, w, z = xgcd(d1, s)
    x, y = w * u, w * v
    A = a1 * a2 // (e * e)
    B = (x * a1 * b2 + y * a2 * b1 + z * (b1 * b2 + D) // 2) // e
    B %= 2 * A
    assert (B * B - D) % (4 * A) == 0, (f1, f2, A, B)
    C = (B * B - D) // (4 * A)
    return reduce((A, B, C))

def forms(D):
    out = []
    for a in range(1, isqrt(-D // 3) + 1):
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a): continue
            c = (b * b - D) // (4 * a)
            if c < a or (c == a and b < 0): continue
            if gcd(gcd(a, abs(b)), c) != 1: continue
            out.append((a, b, c))
    return out

def identity(D):
    return reduce((1, D % 2, (D % 2 - D) // 4))

def structure(D, check=False):
    """Return (h, invariant factors) from element-order statistics."""
    G = forms(D); h = len(G); e = identity(D)
    Gs = set(G)
    if check:
        for f in G:
            assert compose(f, e, D) == f
            assert compose(f, (f[0], -f[1], f[2]) if True else f, D) == e or compose(f, reduce((f[0], -f[1], f[2])), D) == e
        for _ in range(min(300, h * h)):
            f, g, k = random.choice(G), random.choice(G), random.choice(G)
            fg = compose(f, g, D)
            assert fg in Gs and fg == compose(g, f, D)
            assert compose(fg, k, D) == compose(f, compose(g, k, D), D)
    orders = []
    for f in G:
        n, g = 1, f
        while g != e:
            g = compose(g, f, D); n += 1
        orders.append(n)
    return h, invariants(Counter(orders), h)

def invariants(cnt, h):
    # number of elements with order dividing n determines the group
    inv = []
    fac = factorint(h)
    parts = {}
    for q, k in fac.items():
        # sizes of G[q^j]
        sizes = []
        for j in range(0, k + 1):
            sizes.append(sum(c for o, c in cnt.items() if (q ** j) % o == 0))
        # rank_j = log_q(sizes[j]/sizes[j-1]) = #cyclic factors of order >= q^j
        r = []
        for j in range(1, k + 1):
            t = sizes[j] // sizes[j - 1]; m = 0
            while t > 1: t //= q; m += 1
            r.append(m)
        # number of cyclic factors of exact order q^j = r_j - r_{j+1}
        exps = []
        for j in range(k):
            nxt = r[j + 1] if j + 1 < k else 0
            exps += [j + 1] * (r[j] - nxt)
        parts[q] = sorted(exps)
    # invariant factors d1 | d2 | ...
    rank = max(len(v) for v in parts.values()) if parts else 0
    invf = [1] * rank
    for q, ex in parts.items():
        ex = [0] * (rank - len(ex)) + ex
        for i in range(rank): invf[i] *= q ** ex[i]
    return [d for d in invf if d > 1]

if __name__ == '__main__':
    for D in (-4 * 419, -419, -3299, -4027, -4 * 3299, -23, -56, -4 * 41 * 1, -3 * 4 * 4 + 0, -3896):
        print(D, structure(D, check=True))
