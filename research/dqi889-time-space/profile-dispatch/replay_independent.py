"""Verify KMB packet replay on the same inputs, with independent HMR coins."""

import argparse
import hashlib
import json
from pathlib import Path

from verify import independent
from verify_native import fixtures, ref


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kmb", type=Path)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("native_receipt", type=Path)
    parser.add_argument("--panel", action="append")
    args = parser.parse_args()
    records = [json.loads(line) for line in args.native_receipt.read_text().splitlines()]
    with args.kmb.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == records[0]["kmb_sha256"]
    for panel, (data, public, phase, profiles) in fixtures(args.fixture).items():
        if args.panel and panel not in args.panel:
            continue
        native = next(r for r in records[1:] if r["row"]["panel"] == panel and r["row"]["seed"] == 37)
        rows = [
            dict(raw=ref.words(data[:, i]), mask=ref.words(public[:, i]),
                 coefficient_phase=int(phase[i]))
            for i in range(64)
        ]
        decoded = independent(args.kmb, rows, 459031, phase_tape=True)
        for actual, expected in zip(decoded, native["shot"], strict=True):
            assert actual["value"] == int(expected["restore_error"])
            assert actual["scratch"] == int(expected["work_or_selector_error"])
            assert actual["mask"] == int(expected["mask_error"])
            assert actual["paid"] == native["row"]["mean_paid"]
            assert actual["phase"] == int(expected["expected_phase"] != expected["actual_phase"])
        print(json.dumps(dict(panel=panel, shots=64, seed=459031, native_seed=37,
                              restore=sum(x["value"] for x in decoded),
                              workspace=sum(x["scratch"] for x in decoded),
                              mask=sum(x["mask"] for x in decoded),
                              phase=sum(x["phase"] for x in decoded),
                              paid=decoded[0]["paid"], matched_native=True)), flush=True)
