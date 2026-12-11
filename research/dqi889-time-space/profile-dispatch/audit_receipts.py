"""Audit the supported profiles, regression guards and counterexample receipts."""

import argparse
import json
from pathlib import Path


def jsonl(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8-sig").splitlines()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    expected = {
        "reference": (888, 298473, 322, 2, None, 322, 258),
        "totalized": (888, 299551, 0, 0, 152, 152, 128),
        "dispatch": (889, 515950, 0, 0, 24, 24, 0),
        "shared": (889, 511548, 0, 0, 24, 24, 0),
        "selector": (889, 7988, 0, 0, 0, 0, 0),
    }
    panels = {"fixed", "broad_0", "broad_1", "leaf_all_weights", "gap_all_weights"}
    inputs = {}
    for name, (q, paid, *errors) in expected.items():
        header, *records = jsonl(args.run / f"native-{name}.jsonl")
        assert header["qubits"] == q
        rows = [r["row"] for r in records]
        assert {(r["panel"], r["seed"]) for r in rows} == {(p, s) for p in panels for s in (37, 217)}
        assert len(rows) == 10
        assert all(r["candidate"] == name and r["shots"] == 64 and r["mean_paid"] == paid
                   and r["mask"] == 0 for r in rows)
        for key, want in zip(("restore", "work_or_selector", "phase", "union", "supported_errors"), errors):
            if want is not None:
                assert sum(r[key] for r in rows) == want, (name, key)
        for record in records:
            ids = [x["input_sha256"] for x in record["shot"]]
            assert len(ids) == 64
            panel = record["row"]["panel"]
            assert ids == inputs.setdefault(panel, ids)
    for name, witness_file in (("dispatch", "phase-witness.json"), ("shared", "phase-witness-shared.json")):
        independent = jsonl(args.run / f"independent-{name}.jsonl")
        assert {r["panel"] for r in independent} == panels and len(independent) == 5
        assert all(r["matched_native"] and r["shots"] == 64 and r["paid"] == expected[name][1]
                   for r in independent)
        witness = json.loads((args.run / witness_file).read_text(encoding="utf-8"))
        assert witness["raw_pade_cpu_cases"] == 320 and witness["raw_pade_weights"] == list(range(36))
        assert witness["witness"]["actual_phase"] != witness["witness"]["expected_phase"]
        assert not any(witness["witness"][key] for key in ("restore_error", "work_or_selector_error", "mask_error"))
    print("Five paired Native replays, two independent replays, and one-bit witnesses match the recorded gates.")
