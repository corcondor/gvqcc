"""Certificate for the lower bound: every program that at some time holds each
intermediate P_1..P_27 (as linear functions of its registers) uses at least
sum(j+7)=567 products, because {1, 67 inputs, 567 coefficients of P_j} are
linearly independent functions of the inputs.

(1) over GF(4096): rank of an evaluation matrix at random inputs.
(2) over GF(2), bit level (free bit-linear maps, count AND/Toffoli gates):
    rank of 1 + 12*634 Boolean functions -> at least 12*567 = 6804 Toffolis.
"""
import random

import numpy as np

from gf import W, mul, padd, pmul, EXP, LOG

rng = random.Random(99)
EXPN = np.array(EXP + [0] * 20000, dtype=np.uint16)
LOGN = np.array(LOG, dtype=np.int32)
LOGN[0] = 10000                      # any product with zero lands in the zeros


def values():
    """one random input: returns [1] + inputs + all P_j coefficients."""
    A = [None] + [[rng.randrange(4096), rng.randrange(4096)] for _ in range(27)]
    Pm1 = [rng.randrange(4096) for _ in range(6)]
    P0 = [rng.randrange(4096) for _ in range(7)]
    out = [1] + Pm1 + P0 + [c for a in A[1:] for c in a]
    p, q = P0, Pm1
    for j in range(1, 28):
        p, q = padd(pmul(A[j], p), pmul(W[j], q)), p
        assert len(p) == j + 7
        out += p
    return out


def rank_gf4096(M):
    M = M.copy()
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        nz = np.nonzero(M[r:, c])[0]
        if not len(nz):
            continue
        i = r + int(nz[0])
        M[[r, i]] = M[[i, r]]
        piv = M[r]
        lp = LOGN[int(piv[c])]
        piv = EXPN[(LOGN[piv] - lp) % 4095]
        piv[M[r] == 0] = 0
        M[r] = piv
        below = M[r + 1:, c]
        idx = np.nonzero(below)[0] + r + 1
        if len(idx):
            f = M[idx, c]
            prod = EXPN[LOGN[f][:, None] + LOGN[piv][None, :]]
            M[idx] ^= prod
        r += 1
        if r == rows:
            break
    return r


def main():
    nf = 1 + 67 + 567
    sample = values()
    assert len(sample) == nf
    M = np.array([values() for _ in range(nf + 25)], dtype=np.uint16)
    r = rank_gf4096(M)
    print("GF(4096): functions", nf, "rank", r, "=> products >= rank - 68 =", r - 68)
    # bit level
    nbits = 1 + 12 * (nf - 1)
    basis = {}
    rank = 0
    for it in range(nbits + 120):
        v = values()
        x = 1
        pos = 1
        for c in v[1:]:
            x |= c << pos
            pos += 12
        while x:
            h = x.bit_length() - 1
            b = basis.get(h)
            if b is None:
                basis[h] = x
                rank += 1
                break
            x ^= b
    print("GF(2): functions", nbits, "rank", rank, "=> Toffolis >= rank - 1 - 12*67 =",
          rank - 1 - 12 * 67)


if __name__ == "__main__":
    main()
