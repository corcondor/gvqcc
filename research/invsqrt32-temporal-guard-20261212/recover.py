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
        == "fb202010d7d696830f0d80af35974de494bc8912b1eceecb6ed2219d40d2ae6b"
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
