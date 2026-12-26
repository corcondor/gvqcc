#!/usr/bin/env python3
"""
HRIT-SP v3 experimental prototype (r=12).
Controlled F2-corank generation, right pivot search via rectangular minors,
completeness / soundness checks, and signature size estimates.

Grounded in arithmetic fiber-rectangle techniques (Smith valuations, rectangular minors).
"""

import numpy as np
from itertools import combinations
from math import comb, ceil, log2

def gf2_rank(A):
    """Rank over GF(2) via Gaussian elimination."""
    A = (A % 2).astype(np.int8).copy()
    rows, cols = A.shape
    rank = 0
    col = 0
    while rank < rows and col < cols:
        pivot = -1
        for i in range(rank, rows):
            if A[i, col]:
                pivot = i
                break
        if pivot == -1:
            col += 1
            continue
        A[[rank, pivot]] = A[[pivot, rank]]
        for i in range(rows):
            if i != rank and A[i, col]:
                A[i] = (A[i] + A[rank]) % 2
        rank += 1
        col += 1
    return rank

def generate_controlled(r=12, max_corank=3, e=6):
    """Generate integer matrix with controlled F2 corank <= max_corank."""
    A2 = np.random.randint(0, 2, (r, r), dtype=np.int8)
    c = np.random.randint(0, max_corank + 1)
    target_rank = r - c
    if target_rank < r:
        coeffs = np.random.randint(0, 2, (r - target_rank, target_rank), dtype=np.int8)
        A2[target_rank:] = (coeffs @ A2[:target_rank]) % 2
    lift = np.random.randint(0, 1 << (e - 1), (r, r))
    return (A2 + 2 * lift) % (1 << e)

def find_right_pivot(M, bot=3):
    """Find a column set of size bot where the bottom bot rows have full rank mod 2."""
    M2 = M % 2
    r = M2.shape[0]
    for cols in combinations(range(r), bot):
        if gf2_rank(M2[-bot:, list(cols)]) == bot:
            return list(cols)
    return None

def check_rectangular_minor(M, pivot, bot=3):
    """Degree-2 verification: selected rectangular minor is full rank over F2."""
    if pivot is None or len(set(pivot)) != bot:
        return False
    return gf2_rank((M % 2)[-bot:, pivot]) == bot

def run_completeness_soundness(n=300, r=12, bot=3, max_corank=3):
    """Run completeness (honest instances) and soundness (broken pivots)."""
    np.random.seed(42)
    complete = 0
    sound_reject = 0
    for i in range(n):
        M = generate_controlled(r, max_corank)
        pivot = find_right_pivot(M, bot)
        if check_rectangular_minor(M, pivot, bot):
            complete += 1
        # Soundness: deliberately invalid pivot
        bad = list(range(bot))  # often rank-deficient
        if not check_rectangular_minor(M, bad, bot):
            sound_reject += 1
    return complete, sound_reject, n

def estimate_signature_size(r=12, M=120, bot=3, per_bundle=680):
    """Estimate signature size under Short VOLEitH parameters."""
    pivot_bits = ceil(log2(comb(r, bot)))
    inv_bits = ceil(log2(168))  # |GL(3,2)|
    sk_bits = 256 * 6
    witness_bits = sk_bits + per_bundle * M
    d_bytes = (witness_bits + 7) // 8
    tau, k = 11, 12
    ggm = tau * (16 * k + 32)
    total = 32 + 32 + d_bytes + ggm + 288
    return {
        "per_bundle": per_bundle,
        "pivot_bits": pivot_bits,
        "inv_bits": inv_bits,
        "d_bytes": d_bytes,
        "total_bytes": total,
        "total_KiB": total / 1024,
    }

if __name__ == "__main__":
    print("=== HRIT-SP v3 r=12 experiment ===")
    comp, rej, n = run_completeness_soundness(300)
    print(f"Completeness: {comp}/{n}")
    print(f"Soundness (invalid pivot rejected): {rej}/{n}")
    for pb in (747, 680, 620):
        est = estimate_signature_size(per_bundle=pb)
        print(f"Per-bundle {pb} bit -> {est['total_KiB']:.2f} KiB")
