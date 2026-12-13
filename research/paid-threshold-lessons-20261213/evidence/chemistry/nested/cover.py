"""Find fixed-handle product images with exact GF(2) elimination."""
import argparse
import ctypes
import json
import struct
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def load_chart(path):
    with path.open("rb") as source:
        words, count_pivots, count_live, count_handles = struct.unpack("<IIII", source.read(16))
        rows = np.fromfile(source, dtype=np.dtype([("bit", "<u4"), ("label", "<u4"),
                                                   ("value", "<u8", (words,))]), count=count_pivots)
        live = np.fromfile(source, dtype="<u8", count=count_live * words).reshape(count_live, words)
        handles = np.fromfile(source, dtype="<u8", count=count_handles * words).reshape(count_handles, words)
    return rows, live, handles


def calculate(rows, live, handles):
    library = ctypes.CDLL(str(HERE / "cover_core.dll"))
    image = np.zeros((len(handles), 24), dtype=np.uint32)
    witnesses = np.zeros((len(handles), 24, 2), dtype=np.uint64)
    operation = library.calculate
    operation.argtypes = [ctypes.c_void_p] * 7 + [ctypes.c_int] * 3
    operation.restype = None
    arrays = [np.ascontiguousarray(array) for array in
              (rows["bit"], rows["label"], rows["value"], live, handles, image, witnesses)]
    operation(*(array.ctypes.data for array in arrays), len(rows), len(live), len(handles))
    assert arrays[-2] is image and arrays[-1] is witnesses
    return image, witnesses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=("basis", "atoms", "pairs", "masked"), default="basis")
    parser.add_argument("--quadratic-relaxation", action="store_true")
    opts = parser.parse_args()
    name = f"{opts.family}-quadratic" if opts.quadratic_relaxation else opts.family
    rows, live, handles = load_chart(HERE / f"chart-{name}.bin")
    metadata = json.loads((HERE / f"chart-{name}.json").read_text())
    image, witnesses = calculate(rows, live, handles)
    ranks = (image != 0).sum(axis=1)
    max_rank = int(max(ranks, default=0))
    cumulative = {}
    for target in image.flat:
        target = int(target)
        while target:
            pivot = target.bit_length()
            if pivot not in cumulative:
                cumulative[pivot] = target
                break
            target ^= cumulative[pivot]
    result = dict(candidates=len(handles), positive=int((ranks != 0).sum()), maximum_rank=max_rank,
                  union_rank=len(cumulative), comparison_old_handles=len(metadata["comparison_old_handle_ids"]),
                  best=[dict(handle=int(i), rows=[(int(a), [int(w) for w in b])
                                                   for a, b in zip(image[i], witnesses[i]) if a])
                        for i in np.flatnonzero(ranks == max_rank)[:32] if max_rank])
    (HERE / f"cover-{name}.json").write_text(json.dumps(result, indent=2) + "\n")
    np.savez_compressed(HERE / f"cover-{name}.npz", image=image, witnesses=witnesses)
    print(result, flush=True)


if __name__ == "__main__":
    main()
