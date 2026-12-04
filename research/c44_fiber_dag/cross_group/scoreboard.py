"""Build the Chemistry research scorecard from measured candidate archives."""
import argparse
import hashlib
import json
import re
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
CIRCUIT_FILES = ["submission.npz"] + [f"angle_k_{i}.kmb" for i in range(15)]

def score(path):
    with ZipFile(path) as bundle:
        names = set(bundle.namelist())
        if len(names) != len(bundle.namelist()):
            raise ValueError(f"Duplicate archive member in {path}")
        prefix = "official" if "official_default.json" in names else "native"
        panels = [json.loads(bundle.read(f"{prefix}_{key}.json")) for key in ("default", "fresh")]
        hashes = {name: hashlib.sha256(bundle.read(name)).hexdigest() for name in CIRCUIT_FILES}
        proof = bundle.read("lean.log").decode()
        match = re.search(r"PASS (\d+) transitions, (\d+) HMR/address coefficients, (\d+) paid/pass, (\d+) ops/pass", proof)
        if not match:
            raise ValueError(f"Missing Lean result in {path}")
        values = [int(v) for v in match.groups()]
        if panels[0]["salt"] == panels[1]["salt"]:
            raise ValueError(f"Repeated salt in {path}")
        for measurement in panels:
            assert measurement["verified_shots"] == 78016
            assert measurement.get("word_differences", measurement.get("word_mismatches")) == 0
            assert measurement["resources"]["angles_toffoli"] == 2 * values[2]
            if "inputs_sha256" in measurement:
                assert all(measurement["inputs_sha256"][n] == hashes[n] for n in CIRCUIT_FILES)
            assert measurement["submission_sha256"] == panels[0]["submission_sha256"]
            assert measurement["metrics"] == panels[0]["metrics"]
            assert measurement["status"] == panels[0]["status"]
        result = panels[0]
        resources = result["resources"]
        metrics = result["metrics"]
        eligible = all(panel["status"] == "PASS" for panel in panels) and values[2] <= 3225 and resources["angles_qubits"] <= 128
        return dict(archive=str(path.relative_to(ROOT)), sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                    submission_sha256=result["submission_sha256"], one_body_mha=1000*metrics["error_1"],
                    two_body_mha=1000*metrics["error_2"], lambda_eff=metrics["lambda_eff"],
                    paid_per_pass=values[2], angle_qubits=resources["angles_qubits"], model_qubits=resources["qubits"],
                    lean_transitions=values[0], lean_phase_address_checks=values[1], instructions_per_pass=values[3],
                    shots_per_salt=[p["verified_shots"] for p in panels], eligible=eligible,
                    local_chemistry_cost=result["score"] if eligible else None, reason=result["reason"])

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    files = sorted((ROOT/"candidates").glob("*.zip")) + sorted((ROOT/"interactions/artifacts").glob("*.zip"))
    rows = [score(f) for f in files]
    out = dict(conditions=dict(rank_c=44, paid_limit=3225, angle_width_limit=128, error_limit_mha=20),
               official_local_eligible=sum(row["eligible"] for row in rows),
               kaggle_submission=False, measured_portfolio_score=None, cases=rows)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
