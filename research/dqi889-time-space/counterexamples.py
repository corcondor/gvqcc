"""Save explicit failures of fixed valuation, width-by-erasure and omitted debt."""
from argparse import ArgumentParser
from pathlib import Path
import json

from packed import EXP, ORDER, locator, pack, phase, power, syndrome
from verify import batches_manifest, independent


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("phase_tape", type=Path, help="n4-clean-phase.kmb from kmb_step.py")
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    subgroup = {117 * i: 1 for i in range(35)}
    singular = syndrome(35, subgroup)
    profile = pack(singular)[3]
    assert profile == (35,) and locator([EXP[i] for i in subgroup]) == [1] + [0] * 34 + [1]

    left, right = {0: 1}, {1: power(EXP[1], -1)}
    left_raw, right_raw = syndrome(35, left), syndrome(35, right)
    masks = [1] + [0] * (ORDER - 1)
    assert left_raw[0] == right_raw[0] == 1
    assert phase(left, masks) == 1 and phase(right, masks) == 0

    rows = list(batches_manifest(4, 8, 20261211))
    sound = independent(args.phase_tape, rows, 20261213, True)
    missing = independent(args.phase_tape, rows, 20261213, True, erase_phase=True)
    errors = [row["id"] for row, out in zip(rows, missing) if out["phase"]]
    assert errors and not any(out["phase"] for out in sound)

    out = {
        "maximum_valuation": {"n": 35, "support": subgroup, "syndrome": singular,
                              "profile": profile, "locator": "X^35+1"},
        "discarded_syndrome_collision": {"left": left, "right": right, "left_raw": left_raw,
                                        "right_raw": right_raw, "mask_e0_bit0": [1, 0]},
        "measured_phase_fault": {"seed": 20261213, "cases": len(rows),
                                 "fault": "omit the raw HMR phase, leave its compensation in place",
                                 "wrong_ids": errors, "correct_tape_wrong_ids": []},
        "rank_one_update_composition": {"h": 7, "dimension": 14,
                                       "factors": "I + e_i e_(7+i)^T for i=0,...,6",
                                       "rank_of_product_minus_identity": 7},
    }
    args.output.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
