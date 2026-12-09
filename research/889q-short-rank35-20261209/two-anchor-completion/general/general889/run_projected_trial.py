"""Run the pinned full projected trial and compare receipts shot by shot."""
import argparse
import gc
import shutil
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full889"))

import measure
from full_tape import HEADER, geometries, raw_tape
from kmb_zip_stream import canonical_sha256, load_zip

PARENT = "2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e"
PANEL = measure.BASE_SHA


def compare(reference, output):
    original = measure.read_lines(reference / "paired.jsonl")
    candidate = measure.read_lines(output / "paired.jsonl")
    for expected, old, new in zip(measure.seed_pairs(PANEL, "", 100), original, candidate, strict=True):
        start, sample, measurement = expected
        for row in (old, new):
            if (row["start"], row["sample_seed"], row["measurement_seed"]) != (start, str(sample), str(measurement)):
                raise ValueError(f"wrong paired input or seed at {start}")
    measure.compare(reference, output, base_sha=PARENT, panel_sha=PANEL)


def stock(args):
    with raw_tape(args.tape) as source:
        sizes = geometries(HEADER.unpack(source.read(104))[5:])
    temp = args.out / "canonical-check.kmb"
    if temp.exists():
        raise FileExistsError(temp)
    raw_size = sum(sizes) + (1 << 21)
    c = load_zip(args.tape, args.sha256, "-")
    canonical = None
    roundtrip_error = None
    roundtrip_method = None
    try:
        try:
            canonical = canonical_sha256(c)
            roundtrip_method = "stock writer streamed to a local pipe"
        except (OSError, ValueError) as pipe_error:
            if shutil.disk_usage(args.out).free < raw_size + (1 << 27):
                raise OSError(f"pipe round-trip: {pipe_error}; insufficient space for a temporary KMB") from pipe_error
            c.to_file(str(temp.resolve()), format="kmb")
            canonical = measure.sha(temp)
            roundtrip_method = "stock writer using a temporary file"
    except (OSError, ValueError) as exc:
        # load_zip already checked the raw-KMB SHA against the stock reader's
        # own input. The score can use that identity if stock reserialization
        # fails on this host, with the missing round-trip written to evidence.
        roundtrip_error = str(exc)
    finally:
        if temp.exists():
            temp.unlink()
    if canonical is not None and canonical != args.sha256:
        raise ValueError(f"canonical round-trip identity differs: {canonical}")
    print("stock input SHA-256", args.sha256, "round-trip", canonical or roundtrip_error, flush=True)
    wires = measure.match_interface(c)
    rows = []
    for salt in measure.SALTS:
        for start, data, measurement in measure.seed_pairs(args.sha256, salt, 2):
            sy, masks, expected = measure.ordinary(data)
            row = measure.raw_batch(measure.km, c, wires, sy, masks, expected, measurement, stock=True)
            rows.append(dict(salt=salt, start=start, sample_seed=str(data), measurement_seed=str(measurement), **row))
            print("stock", repr(salt), start, {key: row[key] for key in ("value", "phase", "paid")}, flush=True)
    measure.json_write(args.out / "stock.json", dict(sha256=args.sha256, stock_roundtrip_sha256=canonical,
        stock_roundtrip_error=roundtrip_error, stock_roundtrip_method=roundtrip_method,
        qubits=c.num_qubits, instructions=len(c), rows=rows))
    del c
    gc.collect()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("compare", "stock"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--tape", type=Path)
    parser.add_argument("--sha256")
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    if args.mode == "compare":
        compare(args.reference, args.out)
    else:
        args.out.mkdir(parents=True, exist_ok=True)
        stock(args)
