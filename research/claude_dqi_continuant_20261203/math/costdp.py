"""Exhaustive minimum variable-field-product count in the class
  { evaluation/interpolation of window transfers, binary splits of windows,
    any 2x2 point-merge algorithm found by exhaustive rank search (with and
    without the public determinants), any segmentation of the 27 stages }.
Stage j alone costs j+7.  A window (s,k) costs build(k) + apply(n,k) with
n = s+5 = deg P_{s-1}.
"""
import itertools
import json
import sys
from functools import lru_cache

from rank_search import bilinear_rank
from det_algorithms import best_algorithm, PAT

N = 27
OUTS = [(0, 0), (0, 1), (1, 0), (1, 1)]
SUBSETS = [S for n in range(1, 5) for S in itertools.combinations(range(4), n)]


def pattern(k):
    return 1 if k == 1 else (2 if k == 2 else 3)


@lru_cache(None)
def point_costs(ph, pg, use_det):
    res = {}
    for S in SUBSETS:
        outs = [OUTS[i] for i in S]
        c = bilinear_rank(PAT[ph], PAT[pg], set(outs))
        if use_det:
            c = min(c, best_algorithm(ph, pg, outs)["cost"])
        res[S] = c
    return res


@lru_cache(None)
def cover_table(ph, pg, use_det, maxk):
    """f[(a,b,c,d)] = min cost of a multiset of points such that output i is
    available at >= need_i points."""
    pc = point_costs(ph, pg, use_det)
    A, B, C, D = maxk + 2, maxk + 1, maxk + 1, maxk
    f = [0] * (A * B * C * D)

    def idx(a, b, c, d):
        return ((a * B + b) * C + c) * D + d

    for a in range(A):
        for b in range(B):
            for c in range(C):
                for d in range(D):
                    if not (a or b or c or d):
                        continue
                    need = (a, b, c, d)
                    best = None
                    for S, cost in pc.items():
                        # only subsets that cover at least one remaining need
                        if not any(need[i] for i in S):
                            continue
                        v = f[idx(a - (a > 0 and 0 in S), b - (b > 0 and 1 in S),
                                  c - (c > 0 and 2 in S), d - (d > 0 and 3 in S))] + cost
                        if best is None or v < best:
                            best = v
                    f[idx(a, b, c, d)] = best
    return f, (A, B, C, D)


def needs(k_hi, k_lo, ph, pg, use_det):
    """number of evaluation points needed for each parent core (degree+1);
    zero if that output has no data*data part."""
    k = k_hi + k_lo
    pc = point_costs(ph, pg, use_det)
    base = [k + 1, k, k, k - 1]
    return [base[i] if pc[(i,)] > 0 else 0 for i in range(4)]


def make_merge(use_det, maxk=N):
    @lru_cache(None)
    def merge(k_hi, k_lo):
        ph, pg = pattern(k_hi), pattern(k_lo)
        f, (A, B, C, D) = cover_table(ph, pg, use_det, maxk)
        a, b, c, d = needs(k_hi, k_lo, ph, pg, use_det)
        return f[((a * B + b) * C + c) * D + d]
    return merge


def sequential_cost(s, e):
    return sum(j + 7 for j in range(s, e + 1))


def apply_cost(n, k):
    if k == 1:
        return n + 2
    if k == 2:
        return 3 * n + 6
    return 4 * n + 4 * k - 2


def build_table(merge, maxk=N):
    B = {1: (0, None)}
    for k in range(2, maxk + 1):
        B[k] = min((B[k1][0] + B[k - k1][0] + merge(k - k1, k1), k1) for k1 in range(1, k))
    return B          # B[k] = (cost, length of the earlier ("lo") part)


def tree(B, k):
    if k == 1:
        return 1
    k1 = B[k][1]
    return (tree(B, k1), tree(B, k - k1))


def segmentation(B, allowed=None):
    F = [(0, [])]
    for e in range(1, N + 1):
        best = None
        for s in range(1, e + 1):
            k = e - s + 1
            if k == 1:
                c = e + 7
            else:
                if allowed is not None and not allowed(s, k):
                    continue
                c = B[k][0] + apply_cost(s + 5, k)
            v = (F[s - 1][0] + c, F[s - 1][1] + [(s, k)])
            if best is None or v[0] < best[0]:
                best = v
        F.append(best)
    return F


if __name__ == "__main__":
    assert sequential_cost(1, N) == 567
    for use_det in (False, True):
        merge = make_merge(use_det)
        B = build_table(merge)
        F = segmentation(B)
        print("=== determinant-aware merges:", use_det, "===")
        print("merge(k_hi,k_lo) samples:", {(a, b): merge(a, b) for a, b in
              [(1, 1), (2, 1), (2, 2), (3, 2), (3, 3), (5, 5), (7, 7)]})
        seq_build = {k: k * k + 2 * k - 5 for k in range(2, N + 1)}
        print("k : build(k) optimal | sequential-append build k^2+2k-5")
        print("  " + "  ".join("%d:%d|%d" % (k, B[k][0], seq_build[k]) for k in range(2, N + 1)))
        print("MIN TOTAL (unlimited space):", F[N][0], " baseline 567, saving", 567 - F[N][0])
        print("windows (start,length):", [x for x in F[N][1] if x[1] > 1])
        for s, k in [x for x in F[N][1] if x[1] > 1]:
            print("   window s=%d..%d: seq %d  build %d + apply %d = %d ; tree %s" %
                  (s, s + k - 1, sequential_cost(s, s + k - 1), B[k][0], apply_cost(s + 5, k),
                   B[k][0] + apply_cost(s + 5, k), tree(B, k)))
        # best single window of each length ending at 27
        print("terminal windows k: saving ->",
              {k: sequential_cost(28 - k, 27) - B[k][0] - apply_cost(33 - k, k) for k in range(3, 28)})
        sys.stdout.flush()
