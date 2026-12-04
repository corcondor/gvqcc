"""Check archive member hashes, then run Lean on the actual serialized family."""

import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from zipfile import ZipFile


def check_archive(path, lean):
    checker = Path(__file__).with_name("check_angles.py")
    required = {"submission.npz", *(f"angle_k_{i}.kmb" for i in range(15))}
    print(f"ARCHIVE {path.name} SHA256 {hashlib.sha256(path.read_bytes()).hexdigest()}", flush=True)
    with ZipFile(path) as bundle, tempfile.TemporaryDirectory() as tmp:
        names = bundle.namelist()
        if len(set(names)) != len(names) or "SHA256SUMS" not in names:
            raise ValueError("missing manifest or duplicate archive member")
        hashes = {}
        for line in bundle.read("SHA256SUMS").decode("utf-8").splitlines():
            match = re.fullmatch(r"([a-f0-9]{64})  ([^/\\]+)", line)
            if not match or match[2] in hashes:
                raise ValueError("malformed or duplicate SHA256SUMS entry")
            hashes[match[2]] = match[1]
        if set(hashes) != set(names) - {"SHA256SUMS"} or not required <= set(hashes):
            raise ValueError("manifest and actual member names disagree, or incomplete ANGLE family")
        for name, expected in hashes.items():
            data = bundle.read(name)
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"member SHA256 mismatch for {name}")
            if name in required:
                (Path(tmp) / name).write_bytes(data)
        print(f"Checked all {len(hashes)} member SHA256 values.", flush=True)
        subprocess.run([sys.executable, str(checker), tmp, "--lean", lean], check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("artifact_directory", type=Path)
    parser.add_argument("--lean", default="lean")
    args = parser.parse_args()
    paths = sorted(args.artifact_directory.glob("C44_*.zip"))
    if not paths:
        raise SystemExit("No C44 circuit archives found")
    for path in paths:
        check_archive(path, args.lean)


if __name__ == "__main__":
    main()
