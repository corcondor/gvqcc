import math
import sys
from fractions import Fraction
from itertools import combinations

import kickmix as km
import numpy as np
from emit import parent_lines


def verify(parent, ids, mode="fixed", export=None):
    rows = parent_lines(parent)
    # Simulate both prefixes from identical seeds and then the complete parent KMB.
    x = np.loadtxt(ids, dtype=np.uint64)
    assert len(np.unique(x)) == len(x) and x.min() > 0 and x.max() <= 3133452
    count_witness = len(x)
    if mode == "variable":
        x = np.r_[x, np.array([716, 1274250], dtype=np.uint64)]
    else:
        assert mode == "fixed"
    reg = km.array([km.q(i) for i in range(22)])
    wires = km.array([km.q(i) for i in range(36)])

    def simulate(stop):
        c = km.Circuit("\n".join(rows[:stop]) + "\n")
        s = km.Simulator(
            batch_size=len(x), seed=0, debug_print=False, counting_operations=False
        )
        s.clear_for_shot()
        s.write_across_shots(
            reg, (x[None, :] >> np.arange(22, dtype=np.uint64)[:, None]) & 1 == 1
        )
        s.do(c)
        return s, s.read_across_shots(wires).copy()

    _, a = simulate(10983)
    _, b = simulate(11528)
    s, end = simulate(len(rows))
    assert np.array_equal(
        end, (x[None, :] >> np.arange(36, dtype=np.uint64)[:, None]) & 1 == 1
    )
    weights = [Fraction(rows[i - 1].split()[-1]) / 2 - 1 for i in (10984, 11529)]
    errors0 = []
    limits = []
    labels = []
    gaps = []
    for j, v in enumerate(x):
        phase = Fraction(*s.read_shot_phase(j).as_integer_ratio()) / 2
        base = phase - int(a[25, j]) * weights[0] - int(b[31, j]) * weights[1]
        root = math.isqrt((1 << 130) // int(v))
        target = (root + 1) // 2

        def signed_error(t):
            n, d = t.as_integer_ratio()
            val = (((n << 65) // d) + 1) // 2
            return ((val - target + (1 << 63)) % (1 << 64)) - (1 << 63)

        if mode == "variable":
            errors0.append(signed_error(base))
            limits.append(root >> 25)
            continue
        errors = [abs(signed_error(base)), abs(signed_error(base + sum(weights)))]
        ok = [err <= (root >> 25) for err in errors]
        assert sum(ok) == 1
        labels.append(int(ok[1]))
        gaps.append(max(errors) - (root >> 25))
    info = {}
    if mode == "variable":
        # Use the nearest 64-bit phase of an arbitrary replacement. Rounding
        # a sum and adding rounded terms differ by at most one tick on the circle.
        ea, eb = errors0[-2:]
        ta, tb = limits[-2:]
        assert ea > ta and abs(eb) <= tb
        lo, hi = -ta - ea - 1, ta - ea + 1
        assert -(2**62) < lo <= hi < 0
        assert max(map(abs, errors0)) < 2**62
        # The anchor interval is inside the signed range, so none of the
        # witness phases plus this replacement can wrap around the circle.
        assert eb + hi + 1 < -tb
        for e, t in zip(errors0[:-2], limits[:-2]):
            one = abs(e) > t
            zero = e + hi + 1 < -t
            assert one != zero
            labels.append(int(one))
            gaps.append(abs(e) - t if one else -t - e - hi - 1)
        info = dict(
            anchor_x=[716, 1274250],
            base_error_ticks=[ea, eb],
            tolerance_ticks=[ta, tb],
            necessary_angle_ticks=[lo, hi],
            margin_upper_bound_ticks=tb - abs(eb),
            margin_upper_bound_turns=(tb - abs(eb)) / 2**64,
        )
        if export is not None:
            import gzip
            import struct
            from pathlib import Path

            raw = bytearray()
            for j, value in enumerate(x):
                state = sum(int(bit) << i for i, bit in enumerate(b[:, j]))
                raw.extend(struct.pack("<IQq", int(value), state, errors0[j]))
            Path(export).write_bytes(gzip.compress(bytes(raw), mtime=0))
        x = x[:count_witness]
        b = b[:, :count_witness]
    assert sum(labels) % 2
    wires = [int.from_bytes(np.packbits(col), "big") for col in b]
    counts = []
    for k in range(5):
        count = 0
        for terms in combinations(wires, k):
            z = (1 << ((len(x) + 7) // 8 * 8)) - 1
            for term in terms:
                z &= term
            parity = (z.bit_count() if k else len(x)) % 2
            assert not parity, (k, count)
            count += 1
        counts.append(count)
    return dict(
        verified_inputs=len(x),
        seed=0,
        forced_one=sum(labels),
        forced_zero=len(x) - sum(labels),
        min_violation_ticks=min(gaps),
        checked_monomials_by_degree=counts,
        degree_lower_bound=5,
        **info,
    )


if __name__ == "__main__":
    import json

    print(json.dumps(verify(*sys.argv[1:]), indent=2))
