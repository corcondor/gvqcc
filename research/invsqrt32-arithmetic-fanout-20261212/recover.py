"""Recover the exact 33-angle parent from the new derivative. See NOTICE."""

import hashlib
import json
import sys
from pathlib import Path

import kickmix as km
from build import SHA

root = Path(__file__).resolve().parent


def recover(output):
    candidate = root / "invsqrt.kmb"
    assert (
        hashlib.sha256(candidate.read_bytes()).hexdigest()
        == "d8924d405d40ded130b693084738a7c01f9a2a0399dbe5b28aaf5682620e45a5"
    )
    rows = str(km.Circuit.from_file(str(candidate))).splitlines()
    start = 11664 - 2
    assert rows[start] == "HMR q20 b529"
    rows[start : len(rows) - (34998 - 11711)] = json.loads(
        (root / "original_window.json").read_text()
    )
    for i in (10983, 11528):
        rows.insert(i, "")
    for i, row in json.loads((root / "original_angles.json").read_text()).items():
        rows[int(i)] = row
    assert len(rows) == 34998
    c = km.Circuit("\n".join(rows) + "\n")
    c.to_file(str(output), format="kmb")
    assert hashlib.sha256(Path(output).read_bytes()).hexdigest() == SHA
    print("Recovered parent", SHA)


if __name__ == "__main__":
    recover(sys.argv[1])
