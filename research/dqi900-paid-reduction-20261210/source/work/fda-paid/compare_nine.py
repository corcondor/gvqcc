"""Compare the actual capped two-chart KMB with the 315763.57-paid Native receipts."""
import argparse
import hashlib
import json
import mmap
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

import numpy as np
import zstandard as zstd

from compact659 import WORK, REPLAY, circuit_from_memory
from paired_projection import evaluate


CAP = "7c92559ac62607158deeb4c92766d4eaf6bb28001fa8a74f1c5bda6abdc986bd"
NINE = "6cff62e1710978ccbf59040569f8ce5f3adff31c6f045559b8b589ba3539981a"
COUNTERS = ("CCX", "CCZ", "CSWAP", "HMR")


def verified_tape(path, layout, expected=CAP):
    backing = mmap.mmap(-1, 2_650_000_000)
    digest = hashlib.sha256()
    position = 0
    with path.open("rb") as file, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(file) as reader:
        with memoryview(backing) as ram:
            while position < len(ram):
                with ram[position:min(len(ram), position+(4 << 20))] as dst:
                    count = reader.readinto(dst)
                    if not count:
                        break
                    with dst[:count] as block:
                        digest.update(block)
                    position += count
        if reader.read(1) or digest.hexdigest() != expected:
            raise ValueError("the full capped KMB differs from its recorded digest")
    return circuit_from_memory(backing, position, layout, 2)


def mean(rows):
    n = len(rows)*256
    return dict(shots=n, paid=sum(r["paid"] for r in rows)/n,
                counts={c: sum(row["counts"][c] for row in rows)/n for c in COUNTERS},
                value=sum(r["value"] for r in rows), phase=sum(r["phase"] for r in rows),
                mask=sum(r["mask"] for r in rows), ancilla=sum(r["ancilla"] for r in rows))


def static_counts(path, expected):
    digest = hashlib.sha256()
    histogram = np.zeros(128, dtype=np.int64)
    with path.open("rb") as file, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(file) as reader:
        def read(n):
            block = reader.read(n)
            if len(block) != n:
                raise ValueError("truncated KMB while reading static counts")
            digest.update(block)
            return block

        _, version, qubits, bits, registers, ops, *_ = struct.unpack("<16s4I9Q", read(104))
        if version != 2 or qubits != 900:
            raise ValueError("unexpected KMB header for static counts")
        for _ in range(registers):
            tag, size = struct.unpack("<2Q", read(16))
            if tag:
                raise ValueError("register count and KMB packets differ")
            read(size)
        if struct.unpack("<2Q", read(16)) != (1, ops):
            raise ValueError("missing opcode packet in KMB")
        for pc in range(0, ops, 4 << 20):
            block = read(min(ops-pc,4 << 20))
            histogram += np.bincount(np.frombuffer(block,dtype=np.uint8) & 127,minlength=128)
        while block := reader.read(4 << 20):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError("static-count stream SHA-256 differs from the pinned circuit")
    return dict(sha256=expected, instructions=ops, width=qubits, bits=bits,
                counts={label:int(histogram[code]) for label,code in zip(COUNTERS,(49,48,50,80),strict=True)})


def main(args):
    root = args.project.resolve()
    sys.path[:0] = [str(REPLAY), str(WORK / "dqi-315072"), str(root / "work/900q-score/reuse"),
                   str(root / "work/guarded-uncompute/prior")]
    import port_ledger   # Load the pinned verifier and full-state Native comparison adapter.
    import measure
    from replay659 import FoldedRuntime, tape_digest

    with ZipFile(args.evidence) as source:
        historical = json.loads(source.read("receipts/build.json"))
        pairs = json.loads(source.read("receipts/paired_unfused.json"))
        if historical["sha256"] != NINE or len(pairs) != 4:
            raise ValueError("the comparison archive differs from the original recorded experiment")
    tape, circuit = verified_tape(args.circuit, args.layout)
    if tape_digest(circuit, tape) != CAP:
        raise ValueError("the replay geometry differs from the verified KMB")
    runtime = FoldedRuntime(args.stock, circuit, scored_only=False, fuse_gray=False)
    cases = [(dict(sample_seed=str(p["sample_seed"])), measure.ordinary(int(p["sample_seed"])),
              int(p["measurement_seed"])) for p in pairs]
    current = evaluate(circuit, runtime, cases, measure, args.workers)
    for old,new in zip(pairs,current,strict=True):
        for key in ("input_sha256", "measurement_seed"):
            if new[key] != str(old["after"][key]):
                raise ValueError(f"the matched replay changed {key}")
    info = dict(four_chart=mean([p["before"] for p in pairs]), nine_chart=mean([p["after"] for p in pairs]),
                capped_two_chart=mean(current), capped_sha256=CAP, nine_sha256=NINE,
                pairs=[dict(sample_seed=r["sample_seed"], four=q["before"], nine=q["after"], capped=r)
                       for q,r in zip(pairs,current,strict=True)])
    measure.json_write(args.out, info)
    print(json.dumps({k:v for k,v in info.items() if k!="pairs"}),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "circuit", "layout", "evidence", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--stock", type=Path, default=WORK / "dqi-315072/native_gray.dll")
    parser.add_argument("--workers", type=int, default=4)
    main(parser.parse_args())
