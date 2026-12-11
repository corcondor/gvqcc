"""Test a temporal XOR plus a product controlled by one arbitrary original tap.

No phase or care-table input is assumed. Replays the pinned parent on one
prefix and x=716. The remaining 31 angles are fixed. HMR coins are zero.
See NOTICE and LICENSE.txt where distributed with the parent material.
"""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder))
from trajectory import parse, replay

SHA = "f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"


def pack(a):
    return int.from_bytes(np.packbits(a, bitorder="little"), "little")


def capture(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    ops = parse(path)[2]
    xs = [*range(381 << 13, 382 << 13), 716]
    roots = [math.isqrt((1 << 130) // x) for x in xs]
    tol = np.array([r >> 25 for r in roots], np.int64)
    goal = np.array([((r + 1) >> 1) % (1 << 64) for r in roots], np.uint64)
    seen = set()

    def visit(i, q, active):
        seen.update(q)

    rots, sign, bad, _, unpack = replay(ops, np.array(xs, np.uint32), visit)
    assert bad == 0  # final quantum state equals the initial state, already seen
    high = unpack(sign).astype(np.uint64) << 63
    low = np.zeros(len(xs), np.uint64)
    removed = []
    for i, w, b in rots:
        if i in (10960, 11505):
            removed.append(i)
            continue
        act = unpack(b).astype(np.uint64)
        nxt = low + act * np.uint64(w % (1 << 64))
        high += act * np.uint64(w >> 64) + (nxt < low)
        low = nxt
    assert removed == [10960, 11505]
    e = (high + (low >> 63) - goal).view(np.int64)
    assert np.all((e > -(1 << 62)) & (e < (1 << 62)))
    # x=716 forces the new rotation on. Its rounded signed angle w lies
    # within [lo,hi] ticks. One tick accounts for rounding the sum once.
    assert e[-1] > tol[-1]
    lo = -int(tol[-1]) - int(e[-1]) - 1
    hi = int(tol[-1]) - int(e[-1]) + 1
    assert -(1 << 62) < lo <= hi < 0
    force1 = abs(e) > tol
    force0 = e + hi + 1 < -tol
    assert not (force0 & force1).any()
    care = force0 | force1
    care[-1] = False
    mask = pack(care)
    y = pack(force1) & mask
    # Canonical representative up to complement on the care set.
    raw = {v & mask for v in seen}
    taps = sorted({min(v, v ^ mask) for v in raw})
    info = dict(
        parent_sha256=SHA,
        anchor=716,
        angle_ticks=[lo, hi],
        prefix_inclusive=[xs[0], xs[-2]],
        forced_rows=mask.bit_count(),
        forced_on=y.bit_count(),
        forced_off=(y ^ mask).bit_count(),
        states_including_final=len(ops) + 1,
        raw_tap_values=len(raw),
        tap_classes=len(taps),
    )
    return mask, y, taps, info


def independent(columns):
    piv = {}
    for v in columns:
        while v:
            k = v.bit_length()
            if k not in piv:
                piv[k] = v
                break
            v ^= piv[k]
    return list(piv.values())


def row_view(cols, n):
    size = (n + 7) // 8
    raw = b"".join(v.to_bytes(size, "little") for v in cols)
    bits = np.unpackbits(
        np.frombuffer(raw, np.uint8).reshape(-1, size), axis=1, bitorder="little"
    )[:, :n]
    return [
        int.from_bytes(row, "little")
        for row in np.packbits(bits.T, axis=1, bitorder="little")
    ]


def solve(path):
    import subprocess

    mask, y, taps, info = capture(path)
    basis = independent([mask, *taps])
    aug_rank = len(independent([*basis, y]))
    assert aug_rank == len(basis) + 1 and aug_rank <= 512
    rows = row_view([y, *basis], 8192)
    data = b"".join(v.to_bytes(64, "little") for v in rows)
    data += b"".join(v.to_bytes(1024, "little") for v in [mask, *taps])
    assert sys.byteorder == "little"
    p = subprocess.run(
        [folder / "and_check"], input=data, check=True, stdout=subprocess.PIPE
    )
    tested, matches = map(int, p.stdout.split())
    assert tested == len(taps)
    info.update(
        rank=len(basis),
        augmented_rank=aug_rank,
        tested=tested,
        unrestricted_other_factor_matches=matches,
    )
    print(json.dumps(info, indent=2))
    assert matches == 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent_kmb", type=Path)
    solve(parser.parse_args().parent_kmb)
