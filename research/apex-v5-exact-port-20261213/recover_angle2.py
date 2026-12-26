#!/usr/bin/env python3
"""Recover the accepted ANGLE_2 bank from the pinned Apex V5 KMB."""
from __future__ import annotations

import argparse
import hashlib
import io
from pathlib import Path

import kickmix as km

APEX_SHA = "2273bfebe81d52c20016b2a86d12456c8bdd941c540e0b24b769fdbc090eaef6"
ACCEPTED_SHA = "e6b62ad9444b7f0a16e2e76d1f79961ed1b8a78ab8c4ff5fc85902bffa5e3107"
EXTRA_CONTROLS = (
    6, 9, 52, 55, 56, 57, 60, 65, 66, 67, 68, 69, 70, 72, 73, 74, 77, 79, 84,
    85, 87, 88, 90, 94, 97, 98, 100, 101, 102, 105, 106, 107, 109, 112, 113, 114,
    115, 118,
)


def recover(source: bytes) -> bytes:
    if hashlib.sha256(source).hexdigest() != APEX_SHA:
        raise ValueError("The input is not the pinned Apex V5 ANGLE_2 KMB.")
    original = km.Circuit.from_file(io.BytesIO(source), format="kmb")
    rows = str(original).splitlines()
    flank = [f"CX q{q} q5" for q in EXTRA_CONTROLS]
    middle = rows.index("CCX q47 q5 q13")
    lo, hi = middle - len(flank), middle + len(flank) + 1
    if rows[lo:middle] != flank or rows[middle + 1:hi] != flank[::-1]:
        raise ValueError("The local gate sequence differs from the pinned transform.")
    rows[lo:hi] = [rows[middle]]
    converted = km.Circuit.from_file(io.BytesIO(("\n".join(rows) + "\n").encode()), format="kmx")
    if converted.operation_statistics().num_toffoli_like != 205:
        raise ValueError("The recovered bank does not have the expected paid count.")
    output = io.BytesIO()
    converted.to_file(output, format="kmb")
    data = output.getvalue()
    if hashlib.sha256(data).hexdigest() != ACCEPTED_SHA:
        raise ValueError("The recovered bank does not match the accepted digest.")
    return data


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("apex_angle_2", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = recover(args.apex_angle_2.read_bytes())
    with args.output.open("xb") as output:
        output.write(data)
    print(f"{ACCEPTED_SHA}  {args.output}")


if __name__ == "__main__":
    main()
