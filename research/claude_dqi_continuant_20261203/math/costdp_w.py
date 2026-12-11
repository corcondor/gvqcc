"""Extension of costdp.py: allow products that depend on ONE operand only
(Winograd folding) and compute them at their OWN degree, then interpolate.

Apply  (state v=(p,q'), q'=W_s q, deg p=n; transfer rows (a,b),(c,d)):
   P_e     = (a+q')(b+p) + a*b + p*q'
   P_{e-1} = (c+q')(d+p) + c*d + p*q'
   a*b has degree 2k-1 (2k products), c*d degree 2k-3 (2k-2 products),
   p*q is shared by both rows: min(own degree 2n, output points).
Merge C = H*G: for any subset S of the four outputs
   C_ij = (h_i1+g_2j)(h_i2+g_1j) + h_i1*h_i2 + g_1j*g_2j
   with each correction computed at min(own degree, points that need it);
   the remaining outputs use the best point algorithm of costdp.
"""
import itertools
from functools import lru_cache

import costdp
from costdp import N, OUTS, pattern, point_costs, cover_table, needs, sequential_cost


def apply_bilinear(n, k):
    return costdp.apply_cost(n, k)


def apply_winograd(n, k):
    if k < 3:
        return None
    mains = (n + k + 1) + (n + k)
    vonly = min(n + k + 1, 2 * n)
    return mains + vonly + (2 * k) + (2 * k - 2)


def apply_cost(n, k, allow_w=True):
    b = apply_bilinear(n, k)
    w = apply_winograd(n, k) if allow_w else None
    return (b, "bil") if w is None or b <= w else (w, "win")


merge_point = costdp.make_merge(True)


@lru_cache(None)
def point_subset(k_hi, k_lo, S):
    """best point-algorithm cost for only the outputs in S."""
    ph, pg = pattern(k_hi), pattern(k_lo)
    f, (A, B, C, D) = cover_table(ph, pg, True, N)
    need = needs(k_hi, k_lo, ph, pg, True)
    need = [need[i] if i in S else 0 for i in range(4)]
    a, b, c, d = need
    return f[((a * B + b) * C + c) * D + d]


@lru_cache(None)
def merge_w(k_hi, k_lo):
    """(cost, winograd output subset) for merging H (k_hi) and G (k_lo)."""
    best = (point_subset(k_hi, k_lo, (0, 1, 2, 3)), ())
    if k_hi < 3 or k_lo < 3:          # public entries: keep the point algorithms
        return best
    k = k_hi + k_lo
    pts = [k + 1, k, k, k - 1]
    corrH = [2 * k_hi, 2 * k_hi - 2]  # points for h_i1*h_i2, row i
    corrG = [2 * k_lo, 2 * k_lo - 2]  # points for g_1j*g_2j, column j
    for r in range(1, 5):
        for S in itertools.combinations(range(4), r):
            c = sum(pts[o] for o in S)
            for i in range(2):
                need = [pts[o] for o in S if OUTS[o][0] == i]
                if need:
                    c += min(corrH[i], max(need))
            for j in range(2):
                need = [pts[o] for o in S if OUTS[o][1] == j]
                if need:
                    c += min(corrG[j], max(need))
            rest = tuple(o for o in range(4) if o not in S)
            c += point_subset(k_hi, k_lo, rest) if rest else 0
            if c < best[0]:
                best = (c, S)
    return best


def build_table_w(use_w_merge=True):
    B = {1: (0, None)}
    for k in range(2, N + 1):
        B[k] = min((B[k1][0] + B[k - k1][0]
                    + (merge_w(k - k1, k1)[0] if use_w_merge else merge_point(k - k1, k1)), k1)
                   for k1 in range(1, k))
    return B


def segmentation(B, allow_w=True, allowed=None):
    F = [(0, [])]
    for e in range(1, N + 1):
        best = None
        for s in range(1, e + 1):
            k = e - s + 1
            options = []
            if k == 1:
                options.append((e + 7, "seq"))
            else:
                c, kind = apply_cost(s + 5, k, False)
                options.append((B[k][0] + c, kind))
                if allow_w and apply_winograd(s + 5, k) is not None:
                    options.append((B[k][0] + apply_winograd(s + 5, k), "win"))
            for c, kind in options:
                if allowed is not None and k > 1 and not allowed(s, k, kind):
                    continue
                v = (F[s - 1][0] + c, F[s - 1][1] + [(s, k, kind)])
                if best is None or v[0] < best[0]:
                    best = v
        F.append(best)
    return F


if __name__ == "__main__":
    for use_wm, use_wa in ((False, False), (False, True), (True, False), (True, True)):
        B = build_table_w(use_wm)
        F = segmentation(B, use_wa)
        wins = [x for x in F[N][1] if x[1] > 1]
        print("winograd merges=%-5s winograd apply=%-5s -> min %d (saving %d) windows %s"
              % (use_wm, use_wa, F[N][0], 567 - F[N][0], wins))
        for s, k, kind in wins:
            print("      s=%2d..%2d: sequential %3d  build %3d + apply[%s] %3d"
                  % (s, s + k - 1, sequential_cost(s, s + k - 1), B[k][0], kind,
                     (apply_winograd(s + 5, k) if kind == "win" else apply_bilinear(s + 5, k))))
    B = build_table_w(True)
    print("build(k) with winograd merges:", {k: B[k][0] for k in range(2, N + 1)})
    print("merges where winograd outputs help (k_hi,k_lo):",
          [(a, b) for a in range(1, N) for b in range(1, N - a + 1)
           if merge_w(a, b)[1] and merge_w(a, b)[0] < merge_point(a, b)][:20], "...")
    print("terminal window savings (apply+build vs sequential):")
    for k in range(3, 14):
        s = 28 - k
        seq = sequential_cost(s, 27)
        print("   k=%2d  bilinear %4d   winograd %4d"
              % (k, seq - B[k][0] - apply_bilinear(s + 5, k), seq - B[k][0] - apply_winograd(s + 5, k)))
