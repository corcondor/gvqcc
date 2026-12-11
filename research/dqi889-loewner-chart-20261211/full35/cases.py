"""Independent arithmetic checks for the actual serialized 35-stage tape."""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fraction_free"))
import reference as ref


o = ref.oracle


def reference_history(pairs, shifts):
    """Use pairs and two evolving row gauges, independent of chart switches."""
    active, actual, scale, record = [pair[:] for pair in pairs], [], [1, 1], []
    shifts = list(shifts)
    events = Counter()
    for i, x in enumerate(o.B):
        pivot = min((k for k, value in enumerate(active[i]) if value), key=lambda k: (shifts[k], k))
        free = 1 - pivot
        preferred = min(range(2), key=lambda k: (shifts[k], k))
        p, q = active[i][pivot], active[i][free]
        normal_p, normal_q = (o.product(val, o.inverse(factor)) for val, factor in zip(active[i], scale))
        if pivot == 1:
            normal_p, normal_q = normal_q, normal_p
        record.append(o.product(normal_q, o.inverse(normal_p)))
        actual.append(pivot)
        events["fallbacks"] += (pivot != preferred)
        events["row_one"] += pivot
        shifts[pivot] += 1
        for y, v in zip(o.B[i + 1:], active[i + 1:]):
            v[free] = o.product(p, v[free]) ^ o.product(q, v[pivot])
            v[pivot] = o.product(x ^ y, v[pivot])
            assert v[0] or v[1]
            events["infinite_coordinates"] += (v[pivot] == 0)
        scale[free] = o.product(p, scale[free])
    return record, actual, tuple(shifts), events


def expected_state(raw):
    frame, flattened, shifts = ref.packed_oracle(raw)
    oriented = [flattened[j:j + 2] for j in range(0, len(flattened), 2)]
    canon = [v[::-1] for v in oriented] if shifts == (3, 0) else oriented
    history, pivots, final_shift, events = reference_history(canon, shifts)
    a = o.pack(frame[:35])
    ratios = [o.product(v, o.inverse(u)) if u else 0 for u, v in oriented]
    boundary = a | (o.pack(ratios) << 420) | sum((u == 0) << (840 + i) for i, (u, _) in enumerate(oriented))
    finish = a | (o.pack(history) << 420) | sum(k << (840 + i) for i, k in enumerate(pivots))
    mutable_shifts, compact, head = list(shifts), history.copy(), 0
    exceptions = []
    for i, k in enumerate(pivots):
        if k != min(range(2), key=lambda j: (mutable_shifts[j], j)):
            assert not history[i]
            compact[i], head = head, i + 1
            exceptions.append(head)
        mutable_shifts[k] += 1
    probe, seen = head, []
    while probe:
        seen.append(probe)
        probe = compact[probe - 1]
    assert seen[::-1] == exceptions
    packed = a | (o.pack(compact) << 420) | (head << 875)

    y = o.A[2]
    initial_pair = [(o.t_at(raw, x, o.BETA)) for x in o.A[:2]]
    basis, _, _ = ref.affine_pair(o.A[:2], initial_pair)
    at_y = [ref.dot(row, (1, o.t_at(raw, y, o.BETA))) for row in ref.eval_mat(basis, y)]
    for x, shear, pivot in zip(o.B, history, pivots):
        at_y[1 - pivot] ^= o.product(shear, at_y[pivot])
        at_y[pivot] = o.product(x ^ y, at_y[pivot])
    assert any(at_y)
    handed = (finish & ~(4095 << 24)) | (at_y[0] << 24) | (at_y[1] << 875)
    return boundary, finish, packed, handed, shifts, final_shift, events


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--atom-only", action="store_true")
    a = parser.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(350701)
    atom = []
    for enable in range(2):
        for word in range(4096):
            background = rng.getrandbits(100) << 90
            value = o.inverse(word) if enable and word else word
            for flag in range(2) if word == 0 else (0,):
                entry = background | word << 420 | flag << 840 | enable << 887
                goal = background | value << 420 | (flag ^ (enable and word == 0)) << 840 | enable << 887
                atom.append((entry, goal, 0, 0))
    ref.fixture(a.out, "tower_reciprocal", 889, 0, atom)
    report = {"shots": {"tower_reciprocal": len(atom)}}
    if not a.atom_only:
        legal = [o.moments(*o.case(rng, w, mode)) for w in range(36) for mode in range(8)]
        known, _ = ref.fixed_projection_collision()
        forced = []
        for _ in range(48):
            words = [rng.randrange(4096) for _ in range(70)]
            forced.extend(ref.force_first_values(words, pair) for pair in ((0, 0), (1, 1), (0, 1), (1, 0)))
        arbitrary = [[rng.randrange(4096) for _ in range(70)] for _ in range(72)]
        panel = legal + known + forced + arbitrary
        inputs, forward, reverse, compressed, decompressed = [], [], [], [], []
        handed, returned = [], []
        summary = Counter()
        for row in panel:
            raw = o.pack(row)
            boundary, finish, packed, next_a, shifts, final_shift, events = expected_state(row)
            inputs.append((raw, boundary, 0, 0))
            forward.append((raw, finish, 0, 0))
            reverse.append((finish, raw, 0, 0))
            compressed.append((raw, packed, 0, 0))
            decompressed.append((packed, raw, 0, 0))
            handed.append((raw, next_a, 0, 0))
            returned.append((next_a, raw, 0, 0))
            summary.update(events)
            summary[f"initial_{shifts}"] += 1
            assert sum(final_shift) == 38
        for name, cases in {"a_pair_to_b_projective": inputs, "raw_to_all_b_history": forward,
                            "all_b_history_to_raw": reverse, "raw_to_packed_b_history": compressed,
                            "packed_b_history_to_raw": decompressed, "raw_through_b35_to_a02": handed,
                            "a02_through_b35_to_raw": returned}.items():
            ref.fixture(a.out, name, 889, 0, cases)
            report["shots"][name] = len(cases)
        report.update(legal=len(legal), prior_collision=len(known), forced=len(forced), arbitrary=len(arbitrary),
                      arithmetic_event_counts=summary)
    (a.out / "fixture_summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
