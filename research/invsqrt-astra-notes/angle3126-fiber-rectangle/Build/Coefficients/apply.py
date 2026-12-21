"""Apply the saved binary64 coefficient change in either direction."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def digest(data):
    return sha256(data).hexdigest()


def replay(npz, output):
    cert = json.loads((HERE / "coefficients.json").read_text())
    data = Path(npz).read_bytes()
    if digest(data) == cert["parent"]:
        target = cert["child"]
    elif digest(data) == cert["child"]:
        target = cert["parent"]
    else:
        raise ValueError("Unexpected input archive")
    changes = (HERE / "binary64.npz").read_bytes()
    if digest(changes) != cert["patch"]:
        raise ValueError("Patch has changed")
    with np.load(BytesIO(data), allow_pickle=False) as parent:
        arrays = dict(parent)
    with np.load(BytesIO(changes), allow_pickle=False) as patch:
        for key in ("W", "H2_I"):
            arr = arrays[key]
            diff = patch[key]
            if arr.dtype != "<f8" or arr.shape != diff.shape or diff.dtype != "<u8":
                raise ValueError(key)
            arr.view("<u8")[:] ^= diff
            if not np.isfinite(arr).all():
                raise ValueError("Invalid physical coefficients")
    out = BytesIO()
    np.savez_compressed(out, **arrays)
    if digest(out.getvalue()) != target:
        raise ValueError("Archive layout or payload has changed. Use NumPy 2.3.5")
    with Path(output).open("xb") as fp:
        fp.write(out.getvalue())
    print(target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    args = parser.parse_args()
    replay(args.input, args.output)
