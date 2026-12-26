"""Necessary condition on the last HMR of a 16-product inverse template.

Six Boolean variables, one bit per evaluation point. An invertible linear
change of the ten outcomes has nonzero columns t. The final column costs
no extra product for phase if Z t + w lies in Q(B), with w the erased
coordinate. We require w to be independent of the affine output space.
This does not check the lifetime of w or the previous nine measurements.
"""
from check_projection import output, inputs, phase, checks, reduce_mod
from check_suffix import linear, products, basis

ONES = (1 << 64) - 1
TEMPLATE = [
    0x8888888888888888, 0xf000f000f000f000, 0x0611180006111800, 0x0161016110801080,
    0x0110e001e0010110, 0xc00c033030030cc0, 0x0000000fc0030330, 0x0489100402198002,
    0x80a0060020844824, 0x4160004800841406, 0x8000ca6002204110, 0x0000000000000001,
    0x8480038050240024, 0xc00004a20202c110, 0x3517020004a00198, 0x014190009406a8a8,
]


def charts():
    # Linear maps are stored as images of the six unit vectors.
    generators = [(1, 25, 15, 62, 6, 59), (1, 37, 62, 15, 59, 6), (2, 6, 48, 55, 57, 23)]
    pending = [(1, 12, 4, 30, 3, 49)]
    seen = set(pending)
    while pending:
        current = pending.pop()
        for g in generators:
            new = tuple(linear(g, v) for v in current)
            if new not in seen:
                pending.append(new)
                seen.add(new)
    assert len(seen) == 378
    return sorted(seen)


def rank(values):
    return len(basis(values))


def main():
    affine = [ONES] + output
    q = products(affine)
    qz = q + phase
    assert rank(affine) == 9 and rank(affine + inputs) == 14
    assert rank(q) == 30 and rank(qz) == rank(qz + inputs) == 38
    for chart in charts():
        order = [linear(chart, x) for x in range(64)]
        assert len(set(order)) == 64
        v = [ONES] + inputs + [
            sum(((f >> x) & 1) << i for i, x in enumerate(order)) for f in TEMPLATE
        ]
        assert rank(v) == rank(v + output) == 23
        assert rank(q) + rank(v) - rank(q + v) == 9
        assert rank(qz) + rank(v) - rank(qz + v) == 14
    # The intersections above contain affine, respectively affine + inputs.
    # Equal dimensions give equality of subspaces, independent of the chart.
    rows = basis(q)
    candidates = {}
    for i in range(64):
        f = reduce_mod(linear(inputs, i), rows)
        candidates.setdefault(f, []).append(i)
    assert len(candidates) == 32 and all(len(x) == 2 for x in candidates.values())
    trivial = []
    keep = {}
    for t in range(1, 1024):
        residue = reduce_mod(linear(phase, t), rows)
        assert (residue in candidates) == all((t & h).bit_count() % 2 == 0 for h in checks)
        if not residue:
            trivial.append(t)
        elif residue in candidates:
            keep[t] = candidates[residue]
    assert trivial == [99, 566, 597]
    assert 512 not in keep and keep[560] == [27, 34]
    assert len(keep) == 124 and len(set(map(tuple, keep.values()))) == 31
    print("378 charts, 1023 nonzero columns, 124 candidates for a nonredundant last HMR")


if __name__ == "__main__":
    main()
