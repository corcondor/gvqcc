"""Re-read KMB planes independently with different measurement coins."""

import argparse
import hashlib
from itertools import chain
import json
from pathlib import Path
import random

from check_norm import LOG, SEED, moments, same_norm_rows, mixed_rows
from verify import independent


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kmb", type=Path)
    parser.add_argument("native", type=Path)
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    with args.native.open() as native:
        head = json.loads(next(native))
        records = [row for line in native if (row := json.loads(line))["seed"] == 37]
    with args.kmb.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == head["sha256"]
    rng = random.Random(SEED)
    panels = ("one_norm", "five_initial_zeros", "mixed_norms")
    selected = {panel: [] for panel in panels}
    fixtures = chain(same_norm_rows(rng, not args.quick), mixed_rows(rng))
    for fixture, record in zip(fixtures, records, strict=True):
        bucket = selected[fixture[0]]
        if len(bucket) < 16:
            bucket.append((fixture, record))
    for panel in panels:
        selection = selected[panel]
        rows = [dict(raw=moments(xs, e), mask=m, coefficient_phase=sum(
            (m[LOG[x]] & v).bit_count() for x,v in zip(xs, e)) % 2)
            for (_, _, _, xs, e, m), _ in selection]
        output = independent(args.kmb, rows, 1618033, phase_tape=True)
        for row, (_, native) in zip(output, selection, strict=True):
            assert row["paid"] == native["paid"]
            assert not any(row[key] for key in ("value", "scratch", "mask", "private"))
            assert row["phase"] == (native["target_phase"] ^ native["actual_phase"])
        print(json.dumps(dict(panel=panel, shots=len(output), independent_seed=1618033,
                              paid=output[0]["paid"], matched_native=True)), flush=True)
