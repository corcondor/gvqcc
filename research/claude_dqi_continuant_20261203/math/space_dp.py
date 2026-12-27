"""Space accounting and the space-bounded minimum.

Unit: one GF(4096) register = 12 bits.  "extra" = registers above the 804-bit
baseline (state polynomials + unconsumed A_j), which is an invariant of the
recurrence.  Budget of the real circuit: 47 bits.

Part 1 (numeric certificate): for every window of length k>=3 the coefficients
of the four cores K(s..e), K(s+1..e), K(s..e-1), K(s+1..e-1) are 4k linearly
independent functions (over GF(4096), modulo constants) of the window's 2k
A-coefficients.  So any program that at some moment holds a window transfer
needs >= 4k - 2k = 2k extra registers (24k bits).  The same is checked over
GF(2) for the 48k output bits (so free bit-level linear maps do not help).

Part 2: explicit schedules.
  lenient: cores/A may be measured once no longer needed (their phase debt is
           assumed repaid by a mirrored reverse pass) -> peak 4k+2 registers.
  strict : every erased value is a quadratic function of values still present
           -> the in-place chain K(s..i), K(s+1..i) and the window's A_j are
           retained until the apply is finished.
Part 3: DP over segmentations under each budget.
"""
import random

from gf import W, mul, inv, rank_gf, LOG, EXP
from formulas import K
import costdp


# ---------- part 1 ----------
def cores_at(a_coeffs, s, k, x):
    from gf import peval
    a = [a_coeffs[2 * i] ^ mul(a_coeffs[2 * i + 1], x) for i in range(k)]
    w = [peval(W[s + i], x) for i in range(k)]
    return (K(a, w), K(a[1:], w[1:]), K(a[:-1], w[:-1]), K(a[1:-1], w[1:-1]) if k >= 2 else 0)


def core_coefficients(a_coeffs, s, k):
    """all coefficients of the four cores, by interpolation."""
    from execute import interp_at
    xs = list(range(1, k + 2))
    vals = [cores_at(a_coeffs, s, k, x) for x in xs]
    out = []
    for idx, deg in enumerate((k, k - 1, k - 1, k - 2)):
        if deg < 0:
            continue
        out += interp_at(xs[:deg + 1], [v[idx] for v in vals[:deg + 1]])
    return out


def core_rank(s, k, rng):
    """rank of {1, core coefficients} as functions of the window data, minus 1."""
    n = 4 * k + 12
    samples = []
    for _ in range(n):
        a = [rng.randrange(4096) for _ in range(2 * k)]
        samples.append([1] + core_coefficients(a, s, k))
    cols = list(map(list, zip(*samples)))
    return rank_gf(cols) - 1


def core_bit_rank(s, k, rng):
    """GF(2) rank of the core output bits modulo constants (these functions of
    the window data must all be recoverable from registers)."""
    nout = 48 * k
    nsamp = nout + 80
    rows = []
    for _ in range(nsamp):
        a = [rng.randrange(4096) for _ in range(2 * k)]
        coeffs = core_coefficients(a, s, k)
        bits = 1                                  # constant
        pos = 1
        for c in coeffs:
            bits |= c << pos
            pos += 12
        rows.append(bits)
    basis = {}
    rank = 0
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                rank += 1
                break
    return rank - 1, 12 * len(coeffs)


# ---------- part 2 ----------
def peak_lenient(k):
    return 4 * k + 2                      # registers


def peak_strict(k):
    chain = sum(m + 1 for m in range(2, k + 1)) + sum(m + 1 for m in range(2, k))
    return chain + 2 * k + 2              # retained chain + state growth + temps


def peak_floor(k):
    return 2 * k                          # information-theoretic (k>=3)


def best_under(budget_bits, peak, B):
    allowed = lambda s, k: 12 * peak(k) <= budget_bits
    F = costdp.segmentation(B, allowed)
    return F[27]


if __name__ == "__main__":
    rng = random.Random(5)
    print("part 1: linear independence of window-transfer coefficients")
    for k in range(2, 12):
        for s in sorted({1, 2, 9, 28 - k}):
            r = core_rank(s, k, rng)
            want = 7 if k == 2 else 4 * k
            assert r == want, (s, k, r)
        print("  k=%2d: rank mod constants = %d registers; window A's = %d ; extra >= %d registers"
              % (k, 7 if k == 2 else 4 * k, 2 * k, (7 if k == 2 else 4 * k) - 2 * k))
    for k in (3, 5, 6):
        r, nbits = core_bit_rank(28 - k, k, rng)
        print("  bit level k=%d: GF(2) rank mod constants = %d of %d core bits (window data %d bits)"
              % (k, r, nbits, 24 * k))
        assert r == nbits
    merge = costdp.make_merge(True)
    B = costdp.build_table(merge)
    print("\npart 2/3: minimum total variable field products vs extra clean bits")
    for k in range(2, 14):
        print("  window k=%2d: build %3d | peak extra bits: floor %4d, lenient %4d, strict %5d"
              % (k, B[k][0], 12 * peak_floor(k) if k >= 3 else 36, 12 * peak_lenient(k), 12 * peak_strict(k)))
    for name, peak in (("floor (no schedule achieves less)", peak_floor),
                       ("lenient schedule", peak_lenient), ("strict schedule", peak_strict)):
        print(" ", name)
        prev = None
        for bits in range(0, 3001):
            val = best_under(bits, peak, B)
            if val[0] != prev:
                print("    extra bits >= %4d : %d products, windows %s"
                      % (bits, val[0], [w for w in val[1] if w[1] > 1]))
                prev = val[0]
    for bits in (47,):
        for name, peak in (("floor", peak_floor), ("lenient", peak_lenient), ("strict", peak_strict)):
            print("budget %d bits, %s accounting: %d" % (bits, name, best_under(bits, peak, B)[0]))
