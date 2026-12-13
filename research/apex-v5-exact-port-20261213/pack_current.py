#!/usr/bin/env python3
"""Assemble the 36Q current submission package with the verified Chemistry refit."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
from zipfile import ZIP_DEFLATED, ZipFile

PARENT_ZIP = "fb9fd8ceb6c93a65b3f64cfbee3f57478ba0b5b93763b3352f5177f882b7a111"
INVSQRT = "b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183"
DQI = "1a854030307cec0b0df744ad4be285ca61dac6a7fb8ad0bdea4a8466d4f760c5"


def digest(path: Path) -> str:
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent_zip", type=Path)
    parser.add_argument("invsqrt", type=Path, help="36Q parent.kmb from the highest-scoring hybrid archive")
    parser.add_argument("chemistry_npz", type=Path, help="submission.npz produced by chemistry/replay.py")
    parser.add_argument("output_zip", type=Path)
    args = parser.parse_args()
    pins = json.loads(Path(__file__).with_name("chemistry").joinpath("pins.json").read_text())
    expected = {"dfthcsos/" + k:v for k,v in pins["parent_files"].items()}
    expected.update({"dqi.kmb": DQI, "invsqrt.kmb": INVSQRT,
                     "dfthcsos/submission.npz": pins["candidate_npz_sha256"]})
    replacements = {"invsqrt.kmb": args.invsqrt, "dfthcsos/submission.npz": args.chemistry_npz}
    for name, path in replacements.items():
        if digest(path) != expected[name]:
            raise ValueError(f"{name} does not match the verified input hash.")
    if digest(args.parent_zip) != PARENT_ZIP:
        raise ValueError("The base archive is not the pinned 3185 submission.")
    with ZipFile(args.parent_zip) as old, ZipFile(args.output_zip, "x", ZIP_DEFLATED, compresslevel=1) as new:
        if sorted(old.namelist()) != sorted(expected):
            raise ValueError("The base archive does not have the required 18 members.")
        for name in old.namelist():
            if name in replacements:
                new.write(replacements[name], name)
            else:
                with old.open(name) as source, new.open(name, "w", force_zip64=True) as target:
                    shutil.copyfileobj(source, target, length=1 << 22)
    with ZipFile(args.output_zip) as new:
        for name, sha in expected.items():
            with new.open(name) as source:
                if hashlib.file_digest(source, "sha256").hexdigest() != sha:
                    raise ValueError(f"Repacked file mismatch: {name}")
    print(json.dumps({"members_verified": len(expected), "zip_sha256": digest(args.output_zip),
                      "members": expected}, indent=2))


if __name__ == "__main__":
    main()
