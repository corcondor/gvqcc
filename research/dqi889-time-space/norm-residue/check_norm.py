"""Compare the real raw-syndrome KMB against support-derived phases."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import random

import kickmix as km
import numpy as np
from norm_phase import CLASSES, FIBER, MOMENTS, POINTS, PUBLIC


LOG = {x: j for j, x in enumerate(POINTS)}
EXP = POINTS * 2
SEED = 2026121203


def mul(x, y):
    return EXP[LOG[x] + LOG[y]] if x and y else 0


def power(x, e):
    return POINTS[LOG[x] * e % 4095]


def moments(support, amplitudes):
    out = [0] * MOMENTS
    for x, e in zip(support, amplitudes):
        z = e
        for j in range(MOMENTS):
            z = mul(z, x)
            out[j] ^= z
    return out


def force_initial_zeros(support, zeros):
    assert zeros < len(support)
    out = []
    for root in support:
        derivative = 1
        for other in support:
            if other != root:
                derivative = mul(derivative, root ^ other)
        # e_a*a = a^(d-1-zeros) / P'(a).
        out.append(mul(power(root, len(support) - 2 - zeros), power(derivative, -1)))
    assert moments(support, out)[:zeros+1] == [0] * zeros + [1]
    return out


def point_mask(rng, roots, amps, variant):
    if variant == 0:
        return [0] * 4095
    if variant == 1:
        return [4095] * 4095
    if variant == 2 and roots:
        mask = [0] * 4095
        mask[LOG[roots[0]]] = amps[0] & -amps[0]
        return mask
    return [rng.randrange(4096) for _ in POINTS]


def same_norm_rows(rng, all_classes):
    for ell in range(CLASSES if all_classes else 5):
        for wt in range(36):
            roots = rng.sample(POINTS[ell::CLASSES], wt)
            zeros = (ell + wt) % min(5, wt) if wt else 0
            amp = force_initial_zeros(roots, zeros) if wt else []
            yield "one_norm", ell, wt, roots, amp, point_mask(rng, roots, amp, (ell + wt) % 17)
    for ell in range(CLASSES):
        wt = 6 + (ell % 30)
        roots = rng.sample(POINTS[ell::CLASSES], wt)
        amp = force_initial_zeros(roots, 5)
        yield "five_initial_zeros", ell, wt, roots, amp, point_mask(rng, roots, amp, 2)


def mixed_rows(rng):
    for j in range(64):
        wt = 2 + j % 34
        roots = rng.sample(POINTS, wt)
        while len({LOG[x] % CLASSES for x in roots}) == 1:
            roots = rng.sample(POINTS, wt)
        amp = [rng.randrange(1, 4096) for _ in roots]
        yield "mixed_norms", None, wt, roots, amp, point_mask(rng, roots, amp, 2)


def bits(a):
    return ((np.array(a, dtype=np.uint16)[:, None] >> np.arange(12, dtype=np.uint16)) & 1).reshape(-1).astype(bool)


def run(circuit, cases, seed, exact_guard):
    width, size = circuit.num_qubits, len(cases)
    q = np.zeros((width, size), dtype=bool)
    b = np.zeros((circuit.num_bits, size), dtype=bool)
    expected = []
    identifiers = []
    for lane, (_, _, _, roots, amp, mask) in enumerate(cases):
        raw = moments(roots, amp)
        q[:840, lane] = bits(raw)
        b[:PUBLIC, lane] = bits(mask)
        expected.append(sum((mask[LOG[x]] & e).bit_count() for x, e in zip(roots, amp)) % 2)
        identifiers.append(hashlib.sha256(np.packbits(
            np.concatenate((q[:840, lane], b[:PUBLIC, lane]))
        ).tobytes()).hexdigest())
    sim = km.Simulator(batch_size=size, seed=seed, counting_operations=True)
    sim.use_same_registers_as(circuit)
    qs = km.array([km.q(i) for i in range(width)])
    bs = km.array([km.b(i) for i in range(circuit.num_bits)])
    sim.write_across_shots(qs, q)
    sim.write_across_shots(bs, b)
    sim.do(circuit)
    qr = sim.read_across_shots(qs)
    br = sim.read_across_shots(bs)
    phase = sim.read_phase_flipped_across_shots()
    for lane, (kind, ell, wt, roots, amp, mask) in enumerate(cases):
        yield dict(kind=kind, norm_class=ell, weight=wt, seed=seed, input_sha256=identifiers[lane],
                   target_phase=expected[lane], actual_phase=int(phase[lane]),
                   expected_phase_if_guarded=0 if exact_guard and kind == "mixed_norms" else expected[lane],
                   restored=bool(np.all(qr[:840, lane] == q[:840, lane])),
                   clean=not np.any(qr[840:, lane]), mask=bool(np.all(br[:PUBLIC, lane] == b[:PUBLIC, lane])),
                   private=not np.any(br[PUBLIC:, lane]),
                   paid=int(sim.operation_statistics(lane).num_toffoli_like))


def chunks(source, size):
    batch = []
    for item in source:
        batch.append(item)
        if len(batch) == size:
            yield batch
            batch = []
    if batch:
        yield batch


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kmb", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exact-guard", action="store_true")
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    circuit = km.Circuit.from_file(str(args.kmb))
    rng = random.Random(SEED)
    count = Counter()
    errors = Counter()
    paid = set()
    with args.kmb.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    with args.output.open("w", encoding="utf-8") as stream:
        stream.write(json.dumps(dict(sha256=digest, qubits=circuit.num_qubits, bits=circuit.num_bits)) + "\n")
        for population in (same_norm_rows(rng, not args.quick), mixed_rows(rng)):
            for case in chunks(population, 64):
                for seed in (37, 217):
                    for row in run(circuit, case, seed, args.exact_guard):
                        stream.write(json.dumps(row) + "\n")
                        assert all(row[k] for k in ("restored", "clean", "mask", "private")), row
                        count[row["kind"]] += 1
                        errors[row["kind"]] += row["actual_phase"] != row["target_phase"]
                        paid.add(row["paid"])
                        if args.exact_guard or row["kind"] == "one_norm":
                            assert row["actual_phase"] == row["expected_phase_if_guarded"], row
                stream.flush()
    print(json.dumps(dict(shots=count, full_phase_errors=errors, paid=sorted(paid))), flush=True)
