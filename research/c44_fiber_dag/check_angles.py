"""Run the Lean ANGLE checker on the actual 15 KMBs and NPZ word table."""
import argparse
import hashlib
import io
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--lean", default="lean")
    options = parser.parse_args()
    root = options.directory.resolve()
    proof = Path(__file__).with_name("CheckAngleKMB.lean")
    npz = root / "submission.npz"
    npz_bytes = npz.read_bytes()
    npz_sha = hashlib.sha256(npz_bytes).hexdigest()
    with np.load(io.BytesIO(npz_bytes), allow_pickle=False) as data:
        words = data["angle_words"]
    if (words.shape != (1219, 75) or words.dtype.kind not in "iu"
            or words.min() < 0 or words.max() > 127):
        raise ValueError("expected an integer (1219, 75) seven-bit word table")
    print("NPZ", npz_sha, flush=True)
    files = [root / f"angle_k_{i}.kmb" for i in range(15)]
    before = [digest(f) for f in files]
    for f, sha in zip(files, before):
        print(f.name, sha, flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        raw = Path(tmp) / "angle_words.bin"
        raw.write_bytes(words.astype("uint8").tobytes(order="C"))
        print("angle_words", digest(raw), flush=True)
        subprocess.run([options.lean, "-DwarningAsError=true", "--run",
                        str(proof), str(root), str(raw)], check=True)
    if digest(npz) != npz_sha or [digest(f) for f in files] != before:
        raise RuntimeError("candidate changed during verification")


if __name__ == "__main__":
    main()
