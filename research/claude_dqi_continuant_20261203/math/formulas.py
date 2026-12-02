"""Window formulas F1-F4 for the weighted continuant, for every window (s,k).

Conventions (1-based stages):  P_j = A_j P_{j-1} + W_j P_{j-2}.
Window (s,k): stages s..e, e=s+k-1; input (p,q)=(P_{s-1},P_{s-2}).
All values here are field scalars (a formula that holds for scalar A_j, W_j
holds coefficientwise after evaluation at a point).
Characteristic 2, so no signs.
"""
from gf import mul, inv


def run(a, w, p, q):
    """stage-by-stage recurrence: returns (P_e, P_{e-1})."""
    for x, y in zip(a, w):
        p, q = mul(x, p) ^ mul(y, q), p
    return p, q


def K(a, w):
    """continuant K(stages) by the back recursion; w[0] is never used."""
    k0, k1 = 1, 0
    for i, x in enumerate(a):
        k0, k1 = mul(x, k0) ^ (mul(w[i], k1) if i else 0), k0
    return k0


def det(M):
    M = [r[:] for r in M]
    n = len(M)
    z = 1
    for j in range(n):
        piv = next((i for i in range(j, n) if M[i][j]), None)
        if piv is None:
            return 0
        M[j], M[piv] = M[piv], M[j]
        p = M[j][j]
        z = mul(z, p)
        ip = inv(p)
        for r in range(j + 1, n):
            if M[r][j]:
                f = mul(M[r][j], ip)
                for c in range(j, n):
                    M[r][c] ^= mul(f, M[j][c])
    return z


def prod(xs):
    z = 1
    for x in xs:
        z = mul(z, x)
    return z


# F1: transfer matrix ----------------------------------------------------
def F1(a, w, p, q):
    k = len(a)
    k11 = K(a, w)
    k12 = K(a[1:], w[1:])
    k21 = K(a[:-1], w[:-1])
    k22 = K(a[1:-1], w[1:-1]) if k >= 2 else 0   # K(s+1..s-1)=0
    if k == 1:
        k21, k22 = 1, 0
    Pe = mul(k11, p) ^ mul(mul(w[0], k12), q)
    Pe1 = mul(k21, p) ^ mul(mul(w[0], k22), q)
    return Pe, Pe1, (k11, k12, k21, k22)


# F3: half-size Hessenberg determinant, any weights ----------------------
def S_matrix(a, w):
    """a[0..k-1], w[0..k-1] (w[0] unused).  size ceil(k/2)."""
    k = len(a)
    h, m = k // 2, (k + 1) // 2
    S = [[0] * m for _ in range(m)]
    A = lambda i: a[i - 1]          # 1-based local
    Wt = lambda i: w[i - 1]
    for r in range(1, h + 1):
        for c in range(r, h + 1):
            v = mul(A(2 * r - 1), A(2 * c))
            for t in range(r, c):
                v = mul(v, Wt(2 * t + 1))
            S[r - 1][c - 1] = v
        S[r - 1][r - 1] ^= Wt(2 * r)
        if r >= 2:
            S[r - 1][r - 2] = 1
        if k % 2:
            v = A(2 * r - 1)
            for t in range(r, h + 1):
                v = mul(v, Wt(2 * t + 1))
            S[r - 1][m - 1] = v
    if k % 2:
        if h:
            S[m - 1][h - 1] = 1
        S[m - 1][m - 1] = A(k)
    return S


def F3(a, w):
    return det(S_matrix(a, w))


# F2': aligned proportional pairs, for every alignment --------------------
def pair_data(a, w, npairs):
    """pairs (stage 2i-1, stage 2i) of the local list; w[2i-1]=lam_i*w[2i-2]."""
    c = [1]
    for i in range(npairs):
        lam = mul(w[2 * i + 1], inv(w[2 * i]))
        c.append(mul(c[-1], lam))
    v = [mul(c[i], a[2 * i]) for i in range(npairs)]
    beta = [mul(a[2 * i + 1], inv(c[i + 1])) for i in range(npairs)]
    sig = [0] * (npairs + 1)
    for i in reversed(range(npairs)):
        sig[i] = sig[i + 1] ^ beta[i]
    return c, v, beta, sig


def F4(a, w, start_is_aligned, w_virtual=1, w_virtual_ratio=1):
    """K(window) as one determinant of size about k/2, using proportional pairs.

    a, w: window data (w[0] = weight of the first window stage).
    start_is_aligned: True if stages (1,2),(3,4),... of the window are the
    proportional pairs.  Otherwise a virtual leading stage is prepended
    (weight w_virtual, paired with the first window stage) and we take the
    derivative with respect to its A: column 1 becomes (sigma ; 1).
    For the unaligned case the pair (virtual, first) has lambda = w[0]/w_virtual.
    """
    a = list(a)
    w = list(w)
    if not start_is_aligned:
        a = [0] + a
        wv = w_virtual
        w = [wv] + w
    k = len(a)
    m = k // 2
    c, v, beta, sig = pair_data(a, w, m)
    M = [[(w[2 * i] if i == j else 0) ^ mul(sig[max(i, j)], v[j]) for j in range(m)]
         for i in range(m)]
    if k % 2 == 0:
        if not start_is_aligned:
            for i in range(m):
                M[i][0] = sig[i]
        return mul(c[m], det(M)) if m else 1
    # odd length k = 2m+1: bordered determinant
    wl, al = w[2 * m], a[2 * m]
    N = [M[i] + [wl] for i in range(m)] + [v + [mul(c[m], al)]]
    if not start_is_aligned:
        if m == 0:
            # window is empty after removing the virtual stage
            return 1
        for i in range(m):
            N[i][0] = sig[i]
        N[m][0] = 1
    return det(N)


# F5: normalized pair lifting (two shears per pair), every alignment ------
def lifting(a, w, p, q, start_is_aligned):
    """returns (P_e, P_{e-1}) using normalized pair updates in the aligned core."""
    a = list(a)
    w = list(w)
    if not start_is_aligned:
        p, q = mul(a[0], p) ^ mul(w[0], q), p
        a, w = a[1:], w[1:]
    m = len(a) // 2
    c, v, beta, _ = pair_data(a, w, m)
    E, D = q, p          # E: lower register, D: normalized upper register
    for i in range(m):
        wi = w[2 * i]
        E = mul(wi, E) ^ mul(v[i], D)
        D = mul(wi, D) ^ mul(beta[i], E)
    p, q = mul(c[m], D), E
    if len(a) % 2:
        p, q = mul(a[-1], p) ^ mul(w[-1], q), p
    return p, q
