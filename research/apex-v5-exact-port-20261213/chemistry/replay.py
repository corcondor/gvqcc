"""Apply the recorded coefficient wire-format delta to the pinned ANGLE family."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path, help="dfthcsos directory of submission_3185_verified.zip")
    parser.add_argument("output", type=Path, help="new or empty dfthcsos directory")
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    pins = json.loads((directory / "pins.json").read_text())
    source_files = pins["parent_files"]
    for name, expected in source_files.items():
        path = args.parent / name
        actual = sha(path)
        if actual != expected:
            raise SystemExit(f"{name}: expected {expected}, got {actual}")
    delta_path = directory / "coeff_delta.npz"
    if sha(delta_path) != pins["delta_sha256"]:
        raise SystemExit("coefficient delta hash mismatch")
    with np.load(args.parent / "submission.npz", allow_pickle=False) as parent:
        arrays = {name: parent[name] for name in parent.files}
    with np.load(delta_path, allow_pickle=False) as delta:
        for name in ("W", "H2_I"):
            bits = np.ascontiguousarray(arrays[name], dtype="<f8").view("<u8")
            patch = delta[name]
            if patch.shape != bits.shape or patch.dtype != np.dtype("<u8"):
                raise SystemExit(f"{name}: invalid coefficient delta shape or dtype")
            arrays[name] = np.bitwise_xor(bits, patch).view("<f8")
            if hashlib.sha256(arrays[name].tobytes()).hexdigest() != pins["candidate_array_sha256"][name]:
                raise SystemExit(f"{name}: candidate array hash mismatch")
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        raise SystemExit("output directory must be empty")
    for name in source_files:
        if name.endswith(".kmb"):
            shutil.copy2(args.parent / name, args.output / name)
    candidate = args.output / "submission.npz"
    np.savez_compressed(candidate, **arrays)
    actual = sha(candidate)
    print("NPZ SHA-256", actual)
    if actual != pins["candidate_npz_sha256"]:
        print("Coefficient bytes match. This NumPy version produced different ZIP container bytes.")


if __name__ == "__main__":
    main()
