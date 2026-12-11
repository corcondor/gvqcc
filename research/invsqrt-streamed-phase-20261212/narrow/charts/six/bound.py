"""Necessary nonconstant parity masks, allowing arbitrary integer phase lifts."""

import math

import numpy as np

U = 1 << 64
MAX_X = 3_133_452


def fwht(a):
    """In-place unnormalized Walsh transform modulo 2^64."""
    h = 1
    while h < len(a):
        tile = a.reshape(-1, 2 * h)
        left = tile[:, :h].copy()
        tile[:, :h] += tile[:, h:]
        tile[:, h:] = left - tile[:, h:]
        h *= 2


def ref(start, end, stride=1):
    r = [math.isqrt((1 << 130) // x) for x in range(start, end, stride)]
    return (
        np.array([((z + 1) // 2) % U for z in r], dtype=np.uint64),
        np.array([z >> 25 for z in r], dtype=np.uint64),
    )


def certificate(start, stride=1, bits=20):
    """Test a subcube of x with low/high bits fixed, free bits consecutive."""
    n = 1 << bits
    assert bits >= 4 and start > 0 and stride > 0 and (stride & (stride - 1)) == 0
    assert start & ((n - 1) * stride) == 0 and start + (n - 1) * stride <= MAX_X
    y, tol = ref(start, start + n * stride, stride)
    fwht(y)
    # Work in Z/(2^64). One extra tick per x covers rounding of the
    # pre-verifier phase, even when not exactly on the dyadic grid.
    budget = sum(tol.tolist()) + n
    dist = np.minimum(y, np.uint64(0) - y)[1:]
    index = int(np.argmin(dist))
    required = int(np.count_nonzero(dist > budget))
    sq_budget = n * sum((v + 1) ** 2 for v in tol.tolist())
    residual = 0
    for i, d in enumerate(np.sort(dist).tolist()):
        residual += d * d
        if residual > sq_budget:
            break
    else:
        i = len(dist)
    bound = max(len(dist) - i, required)
    # Generously assume error-free simulation at x=max_x for setting eps.
    tolerance = math.isqrt((1 << 130) // MAX_X) >> 25
    eps = math.pi * tolerance / U / bound
    score = 22 * bound * (0.56 * math.log2(1 / eps) + 5.3) / 4
    return {
        "start": start,
        "stride": stride,
        "last": start + (n - 1) * stride,
        "inputs": n,
        "nonconstant_modes": n - 1,
        "min_distance": int(dist[index]),
        "minimum_mask": index + 1,
        "l1_error_budget": budget,
        "required_by_l1": required,
        "required_by_parseval": len(dist) - i,
        "square_budget": sq_budget,
        "square_sum_if_one_fewer_than_parseval": residual,
        "rotation_floor": bound,
        "optimistic_full_score_floor": score,
    }


if __name__ == "__main__":
    import json

    print(
        json.dumps(
            {"odd": certificate(1, 2), "exponent20": certificate(1 << 20)}, indent=2
        )
    )
