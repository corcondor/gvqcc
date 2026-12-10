"""Replay the exact phase-fold rewrite on the scored 900Q DQI ZIP."""

import argparse
from collections import Counter
from contextlib import contextmanager
import gc
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys
from uuid import uuid4

import numpy as np

from scan_accepted import PIN


ROOT = Path(__file__).resolve().parent
GUARDED = ROOT.parent / "guarded-uncompute"
sys.path.insert(0, str(GUARDED))
import trial
import full_tape as ft
import measure
from score_native256 import Runtime, TapeShape


SHAPE = {0: (), 1: (7,), 2: (5, 6), 3: (2, 3, 4)}
GEOMETRY_INDEX = (1, 2, 5, 7, 8, 9)
SCORED_SHAPE = (ft.MAGIC, 2, 900, 693816, 4165, 159390997)


def planes(raw):
    return (1, *SHAPE[(raw >> 4) & 3], *((8,) if raw & 64 else ()), *((9,) if raw & 128 else ()))


def count_opcodes(payload):
    ops = np.frombuffer(payload, np.uint8)
    counts = np.bincount(ops, minlength=256)
    out = [0] * 10
    for opcode, count in enumerate(counts):
        for tag in planes(opcode):
            out[tag] += int(count)
    return np.array(out, dtype=np.int64)


def tap_header(reader):
    return ft.HEADER.unpack(reader.read(ft.HEADER.size))


def inspect_windows(parent, manifest, *, pin=PIN, geometry=SCORED_SHAPE):
    groups = json.loads(manifest.read_text(encoding="utf-8")) if isinstance(manifest, Path) else manifest
    regions = [group | {"data": {}} for group in groups]
    with ft.raw_tape(parent, "dqi.kmb") as tape:
        reader = ft.Reader(tape)
        header = tap_header(reader)
        if header[:6] != geometry:
            raise ValueError("unexpected input 900Q circuit dimensions")
        for _ in range(header[4]):
            reader.transfer(reader.packet(0))
        sizes = ft.geometries(header[5:])
        reader.packet(1, sizes[1])
        cursor = 0
        before = np.zeros(10, dtype=np.int64)
        for region in regions:
            start, stop = region["start"], region["stop"]
            if not cursor <= start <= stop <= sizes[1]:
                raise ValueError("overlapping or invalid phase windows")
            while cursor < start:
                count = min(start-cursor, 4 << 20)
                before += count_opcodes(reader.read(count))
                cursor += count
            opcodes = reader.read(stop - start)
            region["data"][1] = opcodes
            region["before"] = before.copy()
            before += count_opcodes(opcodes)
            region["after"] = before.copy()
            cursor = stop
        reader.transfer(sizes[1]-cursor)
        for tag in range(2, 10):
            reader.packet(tag, sizes[tag])
            taken = 0
            for region in regions:
                start, stop = (4*int(region[label][tag]) for label in ("before", "after"))
                reader.transfer(start-taken)
                region["data"][tag] = reader.read(stop-start)
                taken = stop
            reader.transfer(sizes[tag]-taken)
        for tag in (10, 11):
            reader.transfer(reader.packet(tag))
        if reader.done() != pin:
            raise ValueError("the full 900Q parent digest does not match")
    return header, regions


def verify_fold(region):
    def decode():
        ptr = [0] * 10
        for raw in region["data"][1]:
            op = {1: bytes([raw])}
            for tag in planes(raw)[1:]:
                op[tag] = region["data"][tag][ptr[tag]:ptr[tag]+4]
                ptr[tag] += 4
                if len(op[tag]) != 4:
                    raise ValueError("truncated operand inside the phase window")
            yield op
    ops = list(decode())
    opcode = lambda gate: gate[1][0]
    first = region["start"]
    seq, left, right = region["seq"], region["l"], region["r"]
    block = ops[:left+right]
    if first != seq[0]-left or left+right != 2*left+1 or opcode(block[left]) & 127 not in (49, 50):
        raise ValueError("unrecognized conjugated involution")
    for begin, end in zip(block[:left], reversed(block[left+1:]), strict=True):
        if not ((begin == end and opcode(begin) & 127 in (17, 33, 34)) or
                (opcode(begin) == 129 and opcode(end) == 1)):
            raise ValueError("the surrounding basis changes do not invert")
    even, odd = [], []
    for index, pc in enumerate(seq):
        if ops[pc-left-first:pc+right-first] != block:
            raise ValueError("the repeated operation has a different basis or condition")
        if index+1 < len(seq):
            between = range(pc+right, seq[index+1]-left)
            level = 0
            for position in between:
                code = opcode(ops[position-first])
                if code & 127 == 1:
                    level += 1 if code == 129 else -1
                    if level < 0:
                        raise ValueError("a phase closes the enclosing condition")
                elif code & 127 not in (0, 16, 32, 48):
                    raise ValueError("a non-diagonal operation interrupts the repetition")
            if level:
                raise ValueError("a phase block has an unbalanced condition")
            (odd if index % 2 == 0 else even).extend(between)
    keep = even + list(range(first, seq[0]+right)) + odd
    if len(seq) % 2 == 0:
        keep.extend(range(seq[-1]-left, region["stop"]))
    if keep != region["keep"] or seq[-1]+right != region["stop"]:
        raise ValueError("reordered phase operations differ from the certified plan")
    updated = [ops[position-first] for position in keep]
    old_paid = Counter(opcode(op) & 127 for op in ops)
    new_paid = Counter(opcode(op) & 127 for op in updated)
    saved = {name: old_paid[code]-new_paid[code] for name, code in (("CCX", 49), ("CCZ", 48), ("CSWAP", 50))}
    if sum(saved.values()) != region["paid_saving"]:
        raise ValueError("phase-fold paid savings differ from the certified plan")
    region["replacement"] = {tag: b"".join(op.get(tag, b"") for op in updated) for tag in range(1, 10)}
    region["saved"] = saved


def emit(parent, manifest, sink, verify=verify_fold, *, pin=PIN, geometry=SCORED_SHAPE):
    header, regions = inspect_windows(parent, manifest, pin=pin, geometry=geometry)
    for region in regions:
        verify(region)
    changes = [0] * 10
    for tag in range(1, 10):
        stride = 1 if tag == 1 else 4
        changes[tag] = sum((len(r["replacement"][tag])-len(r["data"][tag]))//stride for r in regions)
    new_counts = [old+changes[tag] for old, tag in zip(header[5:11], GEOMETRY_INDEX, strict=True)] + list(header[11:])
    bits = header[3]
    digest = hashlib.sha256()

    def write(data):
        digest.update(data)
        sink(data)

    with ft.raw_tape(parent, "dqi.kmb") as tape:
        reader = ft.Reader(tape)
        if tap_header(reader) != header:
            raise ValueError("parent header changed between passes")
        write(ft.HEADER.pack(*header[:3], bits, header[4], *new_counts))
        for _ in range(header[4]):
            size = reader.packet(0)
            write(ft.PACKET.pack(0, size))
            reader.transfer(size, write)
        old_sizes, new_sizes = ft.geometries(header[5:]), ft.geometries(new_counts)
        for tag in range(1, 10):
            stride = 1 if tag == 1 else 4
            reader.packet(tag, old_sizes[tag])
            write(ft.PACKET.pack(tag, new_sizes[tag]))
            cursor = 0
            for region in regions:
                start, stop = (stride*int(region[label][tag]) for label in ("before", "after"))
                reader.transfer(start-cursor, write)
                if reader.read(stop-start) != region["data"][tag]:
                    raise ValueError("a rewrite window changed between passes")
                write(region["replacement"][tag])
                cursor = stop
            reader.transfer(old_sizes[tag]-cursor, write)
        for tag in (10, 11):
            size = reader.packet(tag)
            write(ft.PACKET.pack(tag, size))
            reader.transfer(size, write)
        if reader.done() != pin:
            raise ValueError("parent changed during the emitted rewrite")
    return {"sha256": digest.hexdigest(), "parent_sha256": pin, "instructions": new_counts[0],
            "width": 900, "classical_bits": bits, "windows": len(regions),
            "static_savings": {k: sum(r["saved"][k] for r in regions) for k in regions[0]["saved"]}}


class PipePath:
    suffix = ""

    def __init__(self, address):
        self.address = address

    def resolve(self):
        return self.address


@contextmanager
def candidate_pipe(parent, manifest, script=__file__):
    address = r"\\.\pipe\gvqcc-900-exact-fold-" + uuid4().hex
    with subprocess.Popen([sys.executable, "-B", str(Path(script).resolve()), "pipe", str(parent),
                           str(manifest), address], stdout=subprocess.PIPE, text=True,
                          creationflags=subprocess.CREATE_NO_WINDOW) as worker:
        try:
            if worker.stdout.readline().strip() != "ready":
                raise OSError("could not start the candidate KMB stream")
            yield PipePath(address), worker
        finally:
            if worker.poll() is None:
                worker.terminate()
                worker.wait()


def replay(parent, manifest, report_path):
    if report_path.exists():
        raise FileExistsError(report_path)
    build = emit(parent, manifest, lambda _: None)
    print("pinned 900Q candidate", build, flush=True)
    engine = measure.HERE / "score_native256.dll"
    if measure.sha(engine) != measure.ENGINE_SHA:
        raise ValueError("native adapter fingerprint changed")
    panel = [item for salt in measure.SALTS for item in measure.seed_pairs(PIN, salt, 1)]
    shape = TapeShape(parent, "dqi.kmb")
    syndrome, mask, scratch = measure.official.validate_registers(shape, measure.SPEC)
    wires = measure.km.array(syndrome), measure.km.array(mask), scratch

    def evaluate(runtime):
        rows = []
        for _, data_seed, measurement_seed in panel:
            item = measure.raw_batch(runtime, shape, wires, *measure.ordinary(data_seed), measurement_seed)
            rows.append(item)
            print(item["paid"], item["value"], item["phase"], flush=True)
        return rows

    with Runtime(engine, parent, shape, PIN, "dqi.kmb") as runtime:
        before = evaluate(runtime)
    gc.collect()
    shape.num_ops = build["instructions"]
    with candidate_pipe(parent, manifest) as (address, worker):
        with Runtime(engine, address, shape, build["sha256"]) as runtime:
            receipt, _ = worker.communicate()
            if worker.returncode or json.loads(receipt) != build:
                raise ValueError("native runtime received a different complete candidate tape")
            after = evaluate(runtime)
    for old, new in zip(before, after, strict=True):
        for key in ("input_sha256", "raw_phase_bits", "error_bits", "value_bits", "syndrome", "ancilla", "mask"):
            if old[key] != new[key]:
                raise ValueError(f"parent and candidate differ in {key}")
    total = lambda rows: sum(row["paid"] for row in rows)
    report = {"build": build, "source_submission": 59633099, "shots": 512,
              "mean_paid_before": total(before)/512, "mean_paid_after": total(after)/512,
              "before": before, "after": after,
              "seeds": [{"input": str(a), "measurement": str(b)} for _, a, b in panel]}
    measure.json_write(report_path, report)
    print(json.dumps({k: v for k, v in report.items() if k not in ("before", "after", "seeds")}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pipe", "replay", "hash"))
    parser.add_argument("parent", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", nargs="?")
    args = parser.parse_args()
    if args.mode == "pipe":
        trial.emit_tape = emit
        trial.serve_pipe(args.output, args.parent, args.manifest)
    elif args.mode == "replay":
        replay(args.parent, args.manifest, Path(args.output))
    else:
        print(json.dumps(emit(args.parent, args.manifest, lambda _: None)), flush=True)


if __name__ == "__main__":
    main()
