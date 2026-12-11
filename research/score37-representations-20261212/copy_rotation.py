"""Reduce DFTHC Lambda with an orthogonal change of copy coordinates."""

from argparse import ArgumentParser
from dataclasses import replace
from hashlib import file_digest
from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np
from threadpoolctl import threadpool_limits


def best_angle(a, b):
    """Minimize the two-column L1-square cost over a complete sign/swap period."""
    period = np.pi / 2
    active = (a != 0) | (b != 0)
    a, b = a[active], b[active]
    if len(a) == 0:
        return 0.0, 0.0

    zero = np.mod(np.arctan2(-a, b), period)
    cuts = np.unique(np.r_[0.0, zero, period])
    midpoint = (cuts[:-1] + cuts[1:]) / 2
    c, s = np.cos(midpoint), np.sin(midpoint)
    first_sign = np.sign(a[:, None] * c + b[:, None] * s)
    second_sign = np.sign(b[:, None] * c - a[:, None] * s)
    first_c, first_s = a @ first_sign, b @ first_sign
    second_c, second_s = b @ second_sign, -a @ second_sign
    cosine = (first_c**2 + second_c**2 - first_s**2 - second_s**2) / 2
    sine = first_c * first_s + second_c * second_s
    stationary = np.mod(np.arctan2(-sine, -cosine), 2 * np.pi) / 2
    inside = (cuts[:-1] < stationary) & (stationary < cuts[1:])
    angles = np.r_[cuts, stationary[inside]]

    c, s = np.cos(angles), np.sin(angles)
    one = np.abs(a[:, None] * c + b[:, None] * s).sum(axis=0)
    two = np.abs(b[:, None] * c - a[:, None] * s).sum(axis=0)
    cost = (one**2 + two**2) / 4
    index = int(cost.argmin())
    return float(angles[index]), float(cost[0] - cost[index])


def rotate(copies, sweeps):
    """Apply exact two-column minima, maintaining one orthogonal matrix per block."""
    num_blocks, _, num_copies = copies.shape
    coefficients = copies.copy()
    orthogonal = np.broadcast_to(np.eye(num_copies), (num_blocks, num_copies, num_copies)).copy()
    history = []
    for sweep in range(sweeps):
        total_rotations = 0
        for k in range(num_blocks):
            count, gain = 0, 0.0
            for i, j in combinations(range(num_copies), 2):
                angle, reduction = best_angle(coefficients[k, :, i], coefficients[k, :, j])
                if reduction <= 1e-12:
                    continue
                c, s = np.cos(angle), np.sin(angle)
                turn = np.array([[c, -s], [s, c]])
                coefficients[k][:, (i, j)] = coefficients[k][:, (i, j)] @ turn
                orthogonal[k][:, (i, j)] = orthogonal[k][:, (i, j)] @ turn
                count += 1
                gain += reduction
            history.append(dict(sweep=sweep, block=k, rotations=count, Lambda_reduction=gain))
            total_rotations += count
        if total_rotations == 0:
            break
    assert np.max(np.abs(orthogonal @ orthogonal.transpose(0, 2, 1) - np.eye(num_copies))) < 1e-12
    assert np.max(np.abs(coefficients - copies @ orthogonal)) < 1e-12
    return coefficients, orthogonal, history


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("validator_root", type=Path)
    cli.add_argument("factorization", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--sweeps", type=int, default=3)
    args = cli.parse_args()
    sys.path.insert(0, str(args.validator_root / "verifiers"))
    from dfthcsos import verify
    from dfthcsos.scoreinfra import circuits, dfthc_math

    args.out.mkdir(parents=True, exist_ok=True)
    inputs = verify.load_inputs(args.factorization)
    family = circuits.read_circuit_family(args.factorization.parent)
    with np.load(args.factorization, allow_pickle=False) as original:
        data = dict(original)
    with threadpool_limits(limits=2):
        words, layout, paid = circuits.recover_words_from_circuits(
            family, num_vectors=inputs.num_vectors, num_angles=inputs.num_orbitals - 1,
            seed=37, shots_per_address=2)
        assert np.array_equal(words, data["angle_words"])
        baseline = verify.evaluate_words(inputs, words, data["tree_edges"], layout.brot)
        resources = verify.resource_costs(inputs, family, layout.brot, paid)
        old_two_body = dfthc_math.lambda_h2(inputs.w, inputs.W)
        copies = np.concatenate((data["H2_I"][:, None, :], inputs.w), axis=1)
        rotated, orthogonal, history = rotate(copies, args.sweeps)
        candidate = dict(data, H2_I=rotated[:, 0, :], W=rotated[:, 1:, :])
        weights = candidate["W"]
        offsets = candidate["H2_I"] - np.sum(weights, axis=1)
        candidate_inputs = replace(inputs, w=weights, W=offsets)
        metric = verify.evaluate_words(candidate_inputs, words, data["tree_edges"], layout.brot)
        new_two_body = dfthc_math.lambda_h2(candidate_inputs.w, candidate_inputs.W)
        gram_error = np.max(np.abs(copies @ copies.transpose(0, 2, 1) -
                                   rotated @ rotated.transpose(0, 2, 1)))
        assert abs(old_two_body - new_two_body - sum(h["Lambda_reduction"] for h in history)) < 1e-9
        assert abs((baseline["Lambda"] - metric["Lambda"]) - (old_two_body - new_two_body)) < 1e-9
        assert gram_error < 1e-12
        reason = verify.rejection_reason(metric, resources)
        old_cost = verify.score_from_metrics(baseline, resources)
        cost = verify.score_from_metrics(metric, resources)
        columns = copies.shape[2]
        pairs_per_block = columns * (columns - 1) // 2
        with args.factorization.open("rb") as original:
            source_hash = file_digest(original, "sha256").hexdigest()
        receipt = dict(
            source_factorization_sha256=source_hash,
            baseline_metrics=baseline, candidate_metrics=metric, history=history,
            max_abs_coefficient_gram_error=float(gram_error),
            smallest_coefficient_singular_value_by_block=np.linalg.svd(copies, compute_uv=False)[:, -1].tolist(),
            tested_column_pairs=pairs_per_block * len(history),
            two_body_Lambda_reduction=old_two_body - new_two_body,
            rejection_reason=reason, baseline_cost=old_cost,
            candidate_cost=cost if np.isfinite(cost) else None,
            cost_reduction_fraction=1 - cost / old_cost if np.isfinite(cost) else None,
        )
        if cost < old_cost:
            path = args.out / "rotated_factorization.npz"
            np.savez(path, **candidate)
            np.save(args.out / "rotation.npy", orthogonal)
            receipt["local_full_validation"] = {
                key: verify.verify(family, path, data["tree_edges"], salt=salt)
                for key, salt in (("default", ""), ("notebook-verification", "notebook-verification"))
            }
            assert all(row["status"] == "PASS" for row in receipt["local_full_validation"].values())
    (args.out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="ascii")
    print({key: value for key, value in receipt.items() if key not in ("history", "local_full_validation")},
          flush=True)
    if "local_full_validation" in receipt:
        print({key: row["verified_shots"] for key, row in receipt["local_full_validation"].items()}, flush=True)


if __name__ == "__main__":
    main()
