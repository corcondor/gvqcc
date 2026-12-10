"""Rebuild the exact 7c819f9f tape and port the HMR edit without a raw disk copy."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from dataclasses import dataclass
import hashlib
from importlib.metadata import version
import json
import mmap
from pathlib import Path
import shutil
import struct
import subprocess
import sys

import kickmix as km
import numpy as np
import zstandard as zstd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from folded_runtime import FoldedRuntime, NativeSlice, Section
from score_native256 import operation_counts
import measure
from replay_full import matched, official_both
from charts659 import chart_parts
from compare_matched import packed, lane_ids
from emit_selector import K, Ops, sha

BASE_SHA = "7c819f9f7c7e5e2909fb9a932cabdbff2fb4d52b66b7eb81d617029a2a26a4d9"
BODY_SHA = "a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571"
SEAM_SHA = "a2975df1f7f53303ed4001f97cc1119ec803ac61f736acf714061ee3961f8abe"
PROJECTOR_SHA = {"exact": "23d154e2e83ac0e95d1c00410bec5ec276ab52afd2d8d121d1aa01205ba22e12",
                 "partial": "b9aaa7b69cc82522b292a5c7f82c96e0de65393e4a1bdefb9b75bde1c8c1b317"}
CHUNK = 4 << 20
TAGS = range(1, 10)
PACKET = struct.Struct("<QQ")


@dataclass(frozen=True)
class Piece:
    name: str
    planes: tuple
    classical: bool

    @property
    def sizes(self):
        return tuple(len(plane) for plane in self.planes)


def columns(tape):
    source = memoryview(tape.m).cast("B")
    return tuple(source[start:start + size] for start, size in (tape.cols[tag] for tag in TAGS))


def small(name, ops, classical=True):
    return Piece(name, tuple(memoryview(ops.c[j]).cast("B") for j in TAGS), classical)


def projector(exe, source, sorts, kind, cached):
    limit = 970_000_000 if kind == "exact" else 793_000_000
    raw = mmap.mmap(-1, limit)
    digest = hashlib.sha256()
    size = 0

    def capture(reader, writer=None):
        nonlocal size
        with memoryview(raw) as view:
            while size < limit:
                with view[size:min(size + CHUNK, limit)] as chunk:
                    count = reader.readinto(chunk)
                    if count == 0:
                        break
                    digest.update(chunk[:count])
                    if writer is not None:
                        writer.write(chunk[:count])
                    size += count
            if reader.read(1):
                raise RuntimeError("projector exceeded the unoptimized tape size")

    if cached is None:
        with subprocess.Popen([str(exe.resolve()), str(source), str(sorts), kind], stdout=subprocess.PIPE) as process:
            capture(process.stdout)
            if process.wait():
                raise RuntimeError(f"could not regenerate the {kind} projector after {size:,} bytes")
    elif cached.is_file():
        with cached.open("rb") as handle, zstd.ZstdDecompressor().stream_reader(handle) as reader:
            capture(reader)
    else:
        cached.parent.mkdir(parents=True, exist_ok=True)
        pending = cached.with_suffix(".zst.partial")
        with pending.open("xb") as output:
            try:
                with subprocess.Popen([str(exe.resolve()), str(source), str(sorts), kind], stdout=subprocess.PIPE) as process:
                    with zstd.ZstdCompressor(level=3).stream_writer(output, closefd=False) as encoded:
                        capture(process.stdout, encoded)
                    if process.wait():
                        raise RuntimeError(f"could not regenerate the {kind} projector after {size:,} bytes")
                if digest.hexdigest() != PROJECTOR_SHA[kind]:
                    raise ValueError(f"projector {kind} has unexpected SHA-256 {digest.hexdigest()}")
                output.close()
                pending.rename(cached)
            finally:
                if pending.exists():
                    output.close()
                    pending.unlink()
    if digest.hexdigest() != PROJECTOR_SHA[kind]:
        raise ValueError(f"projector {kind} has unexpected SHA-256 {digest.hexdigest()}")
    result = K.__new__(K)
    result.m = raw
    result.h = struct.unpack_from("<4I9Q", raw, 16)
    result.cols = {}
    position = 104
    while position < size:
        tag, length = PACKET.unpack_from(raw, position)
        position += 16
        if tag in TAGS:
            result.cols[tag] = position, length
        position += length
    if position != size or set(result.cols) != set(TAGS):
        raise ValueError("incomplete projector packet structure")
    for tag in (8, 9):
        offset, length = result.cols[tag]
        view = np.frombuffer(raw, dtype="<u4", offset=offset, count=length // 4)
        if view.max(initial=0) >= result.h[2]:
            raise ValueError("projector contains an out-of-range private bit")
        view += 694204
    print(f"{kind} projector {result.h[4]:,} ops, SHA checked", flush=True)
    return result


def chart_inputs(alias, exact, partial, reset, charts=(0, 1, -1, 137)):
    generated = {}
    proj = {id(tape): Piece(name, columns(tape), True)
            for name, tape in (("seam", exact), ("partial-seam", partial))}

    def append(name, width, parts):
        if width != 1405026 + len(charts) - 4:
            raise ValueError("chart classical width differs")
        generated[name] = [small(name, part, name.startswith("projection")) if isinstance(part, Ops)
                           else proj[id(part[0])] for part in parts]

    chart_parts(alias, exact, partial, reset, append, charts)
    return generated


def patched_body(original, plan):
    pieces = []
    previous = (0,) * 9
    for line in plan.read_text(encoding="utf-8-sig").splitlines():
        marker, *tokens = line.split()
        values = [int(token) for token in tokens]
        if marker != "edit" or len(values) < 18 or (len(values) - 18) % 6:
            raise ValueError("invalid HMR body plan")
        start, stop = tuple(values[:9]), tuple(values[9:18])
        if start[0] + 1 != stop[0] or any(not lo <= a <= b <= n for lo, a, b, n
                                           in zip(previous, start, stop, original.sizes, strict=True)):
            raise ValueError("body HMR edit exceeds operand planes")
        if start != previous:
            pieces.append(Piece("body", tuple(x[a:b] for x, a, b in zip(original.planes, previous, start, strict=True)), False))
        ops = Ops()
        for i in range(18, len(values), 6):
            ops.op(*values[i:i + 6])
        if ops.c[1]:
            pieces.append(small("edit", ops, False))
        previous = stop
    if not pieces or previous == (0,) * 9:
        raise ValueError("empty HMR port plan")
    pieces.append(Piece("body", tuple(x[a:] for x, a in zip(original.planes, previous, strict=True)), False))
    return pieces


class Circuit:
    def __init__(self, alias, pieces, cache, width=1405026, bit_map=None):
        self.pieces = pieces
        self.num_qubits, self.num_bits, self.num_registers = alias.h[1], width, alias.h[3]
        self.bit_map = bit_map
        self.register_data = {name: [km.q(w & 0x7fffffff) if w >> 31 else km.b(w if bit_map is None else int(bit_map[w]))
                                     for w in wires]
                              for name, wires in alias.reg.items()}
        self.sections = [Section(piece.name, piece.sizes) for piece in pieces]
        self.native = (NativeSlice * len(pieces))()
        counts = np.zeros(256, dtype=np.uint64)
        for section, piece, native in zip(self.sections, pieces, self.native, strict=True):
            native.instructions = section.sizes[0]
            for offset, plane in enumerate(piece.planes):
                native.columns[offset] = np.frombuffer(plane, dtype=np.uint8).ctypes.data if len(plane) else None
            key = id(piece)
            if key not in cache:
                raw = np.frombuffer(piece.planes[0], dtype=np.uint8)
                histogram = np.zeros(256, dtype=np.uint64)
                for i in range(0, len(raw), CHUNK):
                    histogram += np.bincount(raw[i:i + CHUNK], minlength=256).astype(np.uint64)
                cache[key] = histogram
            counts += cache[key]
            if piece.classical:
                accepted = {0x01, 0x40, 0x41, 0x42, 0x81, 0xc0, 0xc1, 0xc2}
                native.pure_classical = set(np.flatnonzero(cache[key])) <= accepted
        self.num_ops = sum(piece.sizes[0] for piece in pieces)
        self.stats = operation_counts(counts)

    def __len__(self):
        return self.num_ops

    def operation_statistics(self):
        return self.stats

    @property
    def counts(self):
        return self.stats

    def serialize(self, alias, emit):
        sizes = {j: sum(piece.sizes[j - 1] for piece in self.pieces) for j in TAGS}
        header = bytearray(alias.m[:104])
        struct.pack_into("<I", header, 24, self.num_bits)
        for i, tag in enumerate((1, 2, 5, 7, 8, 9)):
            struct.pack_into("<Q", header, 32 + 8 * i, sizes[tag] // (1 if tag == 1 else 4))
        emit(header)
        for tag, offset, length in alias.sections:
            emit(PACKET.pack(tag, sizes.get(tag, length)))
            if tag not in sizes:
                data = alias.m[offset:offset + length]
                if tag == 0 and self.bit_map is not None:
                    data = bytearray(data)
                    name_size, n = struct.unpack_from("<II", data)
                    words = np.frombuffer(data, dtype="<u4", count=n, offset=8 + name_size)
                    classical = words < 0x80000000
                    words[classical] = self.bit_map[words[classical]]
                emit(data)
                continue
            for piece in self.pieces:
                plane = piece.planes[tag - 1]
                for i in range(0, len(plane), CHUNK):
                    emit(plane[i:i + CHUNK])


def tape_digest(circuit, body, target=None):
    digest = hashlib.sha256()
    if target is None:
        circuit.serialize(body, digest.update)
    else:
        partial = target.with_suffix(".zst.partial")
        params = zstd.ZstdCompressionParameters.from_level(5, window_log=29, enable_ldm=True,
            ldm_hash_log=21, ldm_min_match=64, threads=0)
        try:
            with partial.open("xb") as handle, zstd.ZstdCompressor(compression_params=params).stream_writer(handle) as z:
                offset = 0

                def write(data):
                    nonlocal offset
                    digest.update(data)
                    z.write(data)
                    offset += len(data)
                    if len(data) >= CHUNK and offset % (128 << 20) < CHUNK:
                        if shutil.disk_usage(target.parent).free < 16 << 20:
                            raise OSError("disk is too full to preserve a standalone KMB")

                circuit.serialize(body, write)
            partial.rename(target)
        finally:
            if partial.is_file():
                partial.unlink()
    return digest.hexdigest()


def check_official_errors(baseline, candidate, sha256, engine, out, workers):
    """Replay failing official batches on both tapes with their original seeds."""
    tasks = []
    for name, salt in (("default", ""), ("notebook", "notebook-verification")):
        rows = measure.read_lines(out / f"{name}.jsonl")
        seeds = [(row["start"], int(row["sample_seed"]), int(row["measurement_seed"])) for row in rows]
        if seeds != measure.seed_pairs(sha256, salt):
            raise ValueError(f"{name} does not contain the complete official seed list")
        tasks.extend((name, row) for row in rows if row["value"] or row["phase"])

    runtimes = [FoldedRuntime(engine, circuit, scored_only=True, fuse_gray=False)
                for circuit in (baseline, candidate)]
    wires = [measure.match_interface(circuit) for circuit in (baseline, candidate)]

    def replay(task):
        name, row = task
        args = (*measure.ordinary(int(row["sample_seed"])), int(row["measurement_seed"]))
        old, new = (measure.raw_batch(rt, rt.circuit, interface, *args)
                    for rt, interface in zip(runtimes, wires, strict=True))
        if any(new[key] != row[key] for key in ("value", "phase", "paid")):
            raise ValueError(f"the replay disagrees with {name} batch {row['start'] // 256}")
        old_errors, new_errors = packed(old, "error_bits"), packed(new, "error_bits")
        old_value, new_value = packed(old, "value_bits"), packed(new, "value_bits")
        return dict(salt=name, **row, parent_value=old["value"], parent_phase=old["phase"],
                    parent_paid=old["paid"], introduced=lane_ids(new_errors & ~old_errors),
                    corrected=lane_ids(old_errors & ~new_errors),
                    introduced_value=lane_ids(new_value & ~old_value),
                    raw_phase_changes=lane_ids(packed(old, "raw_phase_bits") ^ packed(new, "raw_phase_bits")))

    with ThreadPoolExecutor(max_workers=workers) as group:
        results = list(group.map(replay, tasks))
    measure.json_write(out / "official-error-pairs.json", results)
    print(f"verified {len(results)} failing official batches against the exact parent", flush=True)


def main(args):
    if version("kickmix") != "1.0.0" or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError("need the pinned official DQI verifier and KickMix 1.0.0")
    args.out.mkdir(parents=True, exist_ok=True)
    source = args.source.resolve()
    seam, sorts = source / "seam_exact.kmb", source / "sorts.tsv"
    if sha(args.body) != BODY_SHA or sha(seam) != SEAM_SHA:
        raise ValueError("the 315792 rebuild inputs differ from the pinned circuit")
    body = K(args.body)
    exact, partial = (projector(args.projector, seam, sorts, kind,
                                None if args.no_projector_cache else args.out / "projectors" / f"{kind}.zst")
                      for kind in ("exact", "partial"))
    reset = tuple(map(int, (source / "reset_union.txt").read_text(encoding="utf-8").split()))
    wrapper = chart_inputs(body, exact, partial, reset)
    before = [part for j in range(4) for part in wrapper[f"projection{j}.kmb"]] + wrapper["transform.kmb"]
    after = wrapper["restore.kmb"]
    original = Piece("body", columns(body), False)
    cache = {}
    baseline = Circuit(body, before + [original] + after, cache)
    calculated = tape_digest(baseline, body)
    if calculated != BASE_SHA:
        raise ValueError(f"full 7c819f9f reconstruction differs: {calculated}")
    print("exact full baseline", calculated, len(baseline), baseline.counts.num_toffoli_like, flush=True)
    candidate = Circuit(body, before + patched_body(original, args.plan) + after, cache)
    if (len(baseline)-len(candidate), baseline.counts.num_toffoli_like-candidate.counts.num_toffoli_like) != (84, 24):
        raise ValueError("unexpected full HMR port cost")
    candidate_sha = tape_digest(candidate, body)
    print("full HMR port", candidate_sha, len(candidate), candidate.counts.num_toffoli_like, flush=True)
    if args.check_errors:
        check_official_errors(baseline, candidate, candidate_sha, args.engine, args.out, args.workers)
        return
    report = dict(baseline_sha256=calculated, sha256=candidate_sha, width=candidate.num_qubits,
                  ops=len(candidate), static_paid=candidate.counts.num_toffoli_like)
    measure.json_write(args.out / "build.json", report)

    def prove_native(circuit, folder):
        # Old 74-operation comparison blocks are replayed by stock native KickMix.
        runtime = FoldedRuntime(args.engine, circuit, scored_only=True, fuse_gray=False)
        matched(runtime, circuit, args.out / folder)
        return runtime

    prove_native(baseline, "paired-parent")
    runtime = prove_native(candidate, "paired-candidate")
    if args.output:
        try:
            if tape_digest(candidate, body, args.output) != candidate_sha:
                raise ValueError("standalone port differs from its measured tape")
        except OSError as failure:
            print(f"standalone compressed output skipped: {failure}", flush=True)
    if args.official:
        official_both(runtime, candidate, candidate_sha, args.out, args.workers, ("", "notebook-verification"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("projector", "source", "body", "plan", "engine", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--official", action="store_true")
    parser.add_argument("--check-errors", action="store_true")
    parser.add_argument("--no-projector-cache", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", type=Path)
    main(parser.parse_args())
