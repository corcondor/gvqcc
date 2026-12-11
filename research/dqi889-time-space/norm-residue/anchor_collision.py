"""Two legal weights collide after the 34-anchor moment filter."""

import json

from check_norm import LOG, POINTS, moments, mul, power


def evaluate_against_roots(x, roots):
    result = 1
    for y in roots:
        result = mul(result, x ^ y)
    return result


def multiply_linear(poly, x):
    extended = [0] * (len(poly) + 1)
    for i, p in enumerate(poly):
        extended[i] ^= mul(x, p)
        extended[i+1] ^= p
    return extended


def filter_moments(raw, anchor):
    coeff = [1]
    for root in anchor:
        coeff = multiply_linear(coeff, root)
    output = []
    for j in range(36):
        s = 0
        for i, h in enumerate(coeff):
            s ^= mul(h, raw[j+i])
        output.append(s)
    return output


def witness():
    anchor = POINTS[:34]
    outer = POINTS[100:137]
    amp = [power(mul(mul(x, evaluate_against_roots(x, anchor)),
                     evaluate_against_roots(x, [r for r in outer if r != x])), -1)
           for x in outer]
    shared = anchor[:16]
    a = list(zip(shared + outer[:18], [1]*16 + amp[:18]))
    b = list(zip(shared + outer[18:], [1]*16 + amp[18:]))
    raw_a, raw_b = [moments(*zip(*support)) for support in (a, b)]
    r = filter_moments(raw_a, anchor)
    assert len(a) == 34 and len(b) == 35 and raw_a != raw_b
    assert r == filter_moments(raw_b, anchor)
    x, e = outer[0], amp[0]
    return dict(anchor_indices=list(range(34)), ranks=[len(a), len(b)],
                supports=[[(LOG[x], e) for x, e in support] for support in (a, b)],
                raw=[raw_a, raw_b], retained_filtered_moments=r,
                sole_mask_entry=dict(index=LOG[x], value=e & -e),
                target_phases=[1, 0])


if __name__ == "__main__":
    print(json.dumps(witness(), indent=2))
