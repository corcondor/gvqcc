"""Independent finite-field oracle for the serialized handoff and child tapes."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
import json
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import reference as ref


o = ref.oracle
N, F = 35, 4096


def wedge(a, b):
    return ref.mul(a[0], b[1]) ^ ref.mul(a[1], b[0])


def apply_leaf(residuals, shifts, nodes):
    pivot = min((i for i in range(2) if residuals[0][i]), key=lambda i: (shifts[i], i))
    other = 1 - pivot
    transfers, next_shifts = [], tuple(s + (i == pivot) for i, s in enumerate(shifts))
    for point in nodes[1:]:
        leaf = [[0, 0], [0, 0]]
        leaf[pivot][pivot] = point ^ nodes[0]
        leaf[other][pivot] = residuals[0][other]
        leaf[other][other] = residuals[0][pivot]
        transfers.append(leaf)
    return [tuple(ref.dot(row, vec) for row in leaf)
            for leaf, vec in zip(transfers, residuals[1:])], next_shifts, pivot


def expected(raw):
    frame, flattened, shifts = ref.packed_oracle(raw)
    pairs = [tuple(flattened[j:j+2]) for j in range(0, len(flattened), 2)]
    stored = pairs[0][1], pairs[1][1], wedge(pairs[0], pairs[1])
    canonical = [r[::-1] for r in pairs] if shifts == (3, 0) else pairs
    once, mid, first = apply_leaf(canonical, shifts, o.B)
    twice, mid, second = apply_leaf(once, mid, o.B[1:])
    in_pivot_order = [(r[1-second], r[second]) for r in twice]
    thrice, _, third = apply_leaf(twice, mid, o.B[2:])
    both = (thrice[0][1-third], thrice[0][third]), (thrice[-1][1-third], thrice[-1][third])
    assert both[0][0] == wedge(twice[0], twice[1])
    events = (str(shifts), first, second, third, not stored[2])
    live = (int(first ^ (shifts == (3, 0))) << 876) | (int(second != first) << 877)
    live |= (int(frame[1] == 0) << 878) | (int(shifts == (1, 2)) << 880) | (int(third != second) << 888)
    return frame, stored, in_pivot_order, both, live, events


@cache
def inverse_evaluation(points):
    return [[o.power(o.inverse(x), power) for x in points] for power in range(N - 1, -1, -1)]


def raw_from_values(a, b):
    left, right = [tuple(o.fold(o.product(w, v) for w, v in zip(row, values))
                         for row in inverse_evaluation(tuple(points)))
                   for points, values in ((o.A, a), (o.B, b))]
    u = [o.product(x ^ y, o.inverse(o.DELTA)) for x, y in zip(left, right)]
    return u + [x ^ y for x, y in zip(u, right)]


def force_degenerate(rng):
    """Force the genuine pivot zeros using two interpolation constraints."""
    for root_slope, root_intercept in ((0, 0), (0, 1), (1, 0), (1, 1), (19, 76), (1, 4095)):
        a = [root_intercept ^ o.product(root_slope, x) for x in o.A[:2]]
        a += [rng.randrange(F) for _ in o.A[2:]]
        basis, shifts, _ = ref.affine_pair(o.A[:2], a[:2])

        def oriented_at(y, r):
            t = r ^ root_intercept ^ o.product(root_slope, y)
            pair = tuple(ref.dot(row, (1, t)) for row in ref.eval_mat(basis, y))
            return pair[::-1] if shifts == (3, 0) else pair

        z0 = oriented_at(o.B[0], 0)[1]
        slope = z0 ^ oriented_at(o.B[0], 1)[1]
        first = {0, 1, 29, rng.randrange(F)}
        if slope:
            first.add(o.product(z0, o.inverse(slope)))
        for r0 in sorted(first):
            p = oriented_at(o.B[0], r0)
            f = wedge(p, oriented_at(o.B[1], 0))
            d = f ^ wedge(p, oriented_at(o.B[1], 1))
            second = {0, 1, 254, rng.randrange(F)}
            if d:
                second.add(o.product(f, o.inverse(d)))
            for r1 in sorted(second):
                b = [r ^ root_intercept ^ o.product(root_slope, y) for r, y in zip((r0, r1), o.B)]
                b += [rng.randrange(F) for _ in o.B[2:]]
                yield raw_from_values(a, b)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(2026121201)
    weights = [o.moments(*o.case(rng, w, mode)) for w in range(36) for mode in range(8)]
    collision, _ = ref.fixed_projection_collision()
    forced = list(force_degenerate(rng))
    random_raw = [[rng.randrange(F) for _ in range(70)] for _ in range(64)]
    trays = defaultdict(list)
    events = Counter()
    witnesses = []
    for i, raw in enumerate(weights + collision + forced + random_raw):
        frame, stored, pair, ((child, pivot), (last_cross, last_pivot)), live, event = expected(raw)
        events[str(event)] += 1
        origin, packed = o.pack(raw), o.pack(frame)
        seeded = packed | (o.pack(stored) << 840)

        def resumed(j, dirty):
            nonpivot, pivot = pair[j-2]
            return packed | (o.pack(stored[:2] + (nonpivot, dirty ^ pivot)) << 840)

        dirty = rng.randrange(F)
        trays["seed_cache"].append((origin, seeded, 0, 0))
        trays["resume_b02"].append((seeded | dirty << 876, resumed(2, dirty), 0, 0))
        trays["resume_b34"].append((seeded | dirty << 876, resumed(34, dirty), 0, 0))
        trays["raw_to_b02"].append((origin, resumed(2, 0), 0, 0))
        trays["raw_to_b02_undo"].append((origin, origin, 0, 0))
        mask = o.public_mask(rng, 48, i)
        local = o.pack(pair[0] + pair[-1])
        trays["pair_mask_reuse"].append((origin, origin, mask, (local & mask).bit_count() & 1))
        trays["consume_b02_then_b03"].append((origin, packed ^ (child << (22 * 12)), 0, 0))
        trays["consume_b02_then_b03_undo"].append((origin, origin, 0, 0))
        next_pair = packed ^ (child << (22 * 12)) ^ (pivot << (25 * 12))
        trays["third_pivot_at_b03"].append((origin, next_pair, 0, 0))
        trays["third_pivot_at_b03_undo"].append((origin, origin, 0, 0))
        continued = next_pair ^ (last_cross << (26 * 12)) ^ (last_pivot << (27 * 12))
        continued |= (o.pack(stored[:2]) << 840) | live
        trays["third_pivot_live_b03_b34"].append((origin, continued, 0, 0))
        trays["third_pivot_live_b03_b34_undo"].append((origin, origin, 0, 0))
        if i == len(weights) or i == len(weights) + 1:
            witnesses.append({"seed_words": stored, "b02": pair[0], "b03": pair[1], "child": child})
    for name in ("seed_cache", "consume_b02_then_b03", "consume_b02_then_b03_undo"):
        shared = name.replace("_undo", "") + "_shared_flags" + ("_undo" if name.endswith("_undo") else "")
        trays[shared] = trays[name]
    for key, rows in trays.items():
        ref.fixture(args.out, key, 889, 48 if key == "pair_mask_reuse" else 0, rows)
    audit = {
        "weights_0_through_35": len(weights), "fixed_projection_witnesses": witnesses,
        "forced_chart_cases": len(forced), "arbitrary_raw_inputs": len(random_raw),
        "shots_per_tape": {name: len(rows) for name, rows in trays.items()},
        "coverage_(initial_shift,first_pivot,second_pivot,third_pivot,zero_wedge)": events,
    }
    (args.out / "fixture_summary.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
