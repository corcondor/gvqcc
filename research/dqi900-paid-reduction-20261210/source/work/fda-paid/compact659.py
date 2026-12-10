"""Measure compact, full-circuit builds of the pinned 315,792-paid decoder."""
import argparse
from contextlib import redirect_stdout
from importlib.metadata import version
import hashlib
import json
import mmap
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
from zipfile import ZipFile

import zstandard as zstd

from audit_basis import Tape
from coin_check import check as check_coins
from paired_projection import BIT_LIMIT, KEYS, OP_LIMIT, Chart, evaluate


HERE = Path(__file__).resolve().parent
WORK = HERE.parent
REPLAY = WORK / "dqi-315072/rebase"
POLICIES = (
    ("two", (0, -1), 2, 0, 0),
    ("three", (0, 1, -1), 1, 0, 0x124),
    ("four", (0, 1, -1, 137), 0, 0, 0x16d),
    ("three-compact", (0, 1, -1), 1, 0, 0x155),
    ("four-14", (0, 1, -1, 137), 2, 0x155, 0x16d),
    ("sample-three", (0, -1, 1), 1, 0, 0),
    ("sample-four", (0, -1, 1, 137), 2, 0, 0),
    ("two-frobenius", (-2, -1), 2, 0, 0),
    ("two-shift", (1, -1), 2, 0, 0),
)


def write_plan(path, body, coordinates):
    from emit_selector import K

    source = K(body)
    masks = [source.reg[f"E{j}"] for j in range(4095)]
    syndrome = [[v & 0x7fffffff for v in source.reg[f"S{k}"]] for k in range(70)]
    if [v for word in masks for v in word] != list(range(49140)):
        raise ValueError("the pinned decoder uses a different mask layout")
    with path.open("wb") as stream:
        stream.write(struct.pack("<I", len(coordinates)))
        for shift in coordinates:
            mode = "reciprocal" if shift == -1 else "frobenius" if shift == -2 else "shift"
            chart = Chart(mode, max(0, shift), masks, syndrome)
            inputs = [None]*4095
            for index, destination in enumerate(chart.permutation):
                inputs[destination] = [tuple(masks[index][b] for b in range(12) if row >> b & 1)
                                       for row in chart.coefficients[index]]
            for rows in inputs:
                for sources in rows:
                    stream.write(struct.pack(f"<B{len(sources)}I", len(sources), *sources))
            stream.write(struct.pack("<I", len(chart.quantum)))
            for op, a, b in chart.quantum:
                stream.write(struct.pack("<BII", op-33, a, b))
    source.m.close()
    source.f.close()


def capture(cmd, log, chart_count):
    size = 0
    digest = hashlib.sha256()
    memory = mmap.mmap(-1, 2_650_000_000)
    with log.open("wb") as stderr:
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=stderr) as proc:
            with memoryview(memory) as dest:
                while size < len(dest):
                    with dest[size:min(len(dest), size+(4 << 20))] as chunk:
                        count = proc.stdout.readinto(chunk)
                        if count == 0:
                            break
                        digest.update(chunk[:count])
                        size += count
                    if size >= 104:
                        _, _, width, bits, _, ops, *_ = struct.unpack_from("<16s4I9Q", dest)
                        if width != 900 or bits > BIT_LIMIT or ops > OP_LIMIT:
                            proc.terminate()
                            raise ValueError(f"outside limits: width {width}, bits {bits}, instructions {ops}")
                if proc.stdout.read(1) or proc.wait():
                    raise ValueError(f"streaming generation failed; inspect {log.name}")
    tape, circuit = circuit_from_memory(memory, size, log, chart_count)
    return tape, circuit, digest.hexdigest()


def circuit_from_memory(memory, size, log, chart_count):
    from replay659 import Circuit, Piece

    tape = Tape(memory, size)
    tape.h, tape.m = tape.header[1:], memory
    marks = re.findall(r"^seam (\d+) ([BE]) ([ \d]+)$", log.read_text(encoding="ascii"), re.M)
    if [(int(k), edge) for k, edge, _ in marks] != [(k, edge) for k in range(chart_count) for edge in "BE"]:
        raise ValueError("incomplete chart boundaries")
    limits = [(0,)*9] + [tuple(map(int, row.split())) for _,_,row in marks]
    limits.append(tuple(len(tape.planes[tag]) for tag in range(1,10)))
    pieces = []
    for index, (a, b) in enumerate(zip(limits, limits[1:])):
        name = "interleaved"
        if index % 2:
            name = "seam" if index == 1 else "seam-part-" + str(index // 2)
        pieces.append(Piece(name, tuple(tape.planes[tag][a[tag-1]:b[tag-1]] for tag in range(1,10)), bool(index % 2)))
    return tape, Circuit(tape, pieces, {}, tape.num_bits)


def save_verified(cmd, log, target, expected):
    digest = hashlib.sha256()
    params = zstd.ZstdCompressionParameters.from_level(9, window_log=29, enable_ldm=True,
                                                        ldm_hash_log=21, ldm_min_match=64, threads=0)
    pending = target.with_suffix(".zst.partial")
    if target.exists() or pending.exists():
        raise FileExistsError(target)
    try:
        with log.open("wb") as stderr, pending.open("xb") as handle:
            with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=stderr) as proc:
                try:
                    with zstd.ZstdCompressor(compression_params=params).stream_writer(handle, closefd=False) as writer:
                        while chunk := proc.stdout.read(4 << 20):
                            if shutil.disk_usage(target.parent).free < 12 << 20:
                                raise OSError("insufficient disk space for the complete KMB")
                            digest.update(chunk)
                            writer.write(chunk)
                    if proc.wait() or digest.hexdigest() != expected:
                        raise ValueError("serialized artifact differs from the measured full KMB")
                finally:
                    if proc.poll() is None:
                        proc.terminate()
        with pending.open("rb") as handle, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(handle) as reader:
            restored = hashlib.file_digest(reader, "sha256").hexdigest()
        if restored != expected:
            raise ValueError("decompressing reproduces a different SHA")
        pending.rename(target)
    finally:
        if pending.is_file():
            pending.unlink()
    with target.open("rb") as handle:
        compressed = hashlib.file_digest(handle, "sha256").hexdigest()
    print(json.dumps(dict(sha256=expected, compressed_sha256=compressed, compressed_bytes=target.stat().st_size)), flush=True)
    return compressed


def main(args):
    project = args.project.resolve()
    sys.path[:0] = [str(REPLAY), str(WORK / "dqi-315072"), str(project / "work/900q-score/reuse"),
                   str(project / "work/900q-score/pr680"), str(project / "work/guarded-uncompute/prior")]
    from port_ledger import comparisons
    import measure
    import measure_port
    from replay659 import BODY_SHA, SEAM_SHA, BASE_SHA, FoldedRuntime, official_both, tape_digest, sha

    if version("kickmix") != "1.0.0" or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError("unexpected KickMix or official verifier")
    if args.witnesses:
        measure_port.OLD_PAIRS = args.witnesses
    source = args.source.resolve()
    body, seam = source / "reuse_build/parent_ledger_alias.kmb", source / "seam_exact.kmb"
    if sha(body) != BODY_SHA or sha(seam) != SEAM_SHA:
        raise ValueError("the #659 decoder or its mask projection differs")
    args.out.mkdir(parents=True, exist_ok=True)
    if args.pack:
        if not args.select or not args.output:
            raise ValueError("packing needs a selected measured policy and output path")
        measured = json.loads((args.out / "build.json").read_text(encoding="utf-8"))
        if measured["name"] != args.select:
            raise ValueError("packing requested for a different measured circuit")
    else:
        coins = check_coins(args.stock, args.engine)
    refs = measure.read_lines(args.reference)[:2]
    paired = [(dict(panel="315.792k shared input", sample_seed=r["sample_seed"]),
               measure.ordinary(int(r["sample_seed"])), int(r["measurement_seed"])) for r in refs]
    panels = paired + list(comparisons())
    if args.historical_nine:
        with ZipFile(args.historical_nine) as archive:
            original = json.loads(archive.read("receipts/paired_unfused.json"))
        if len(original) != 4 or any(str(r["sample_seed"]) != old["sample_seed"] or
                                    str(r["measurement_seed"]) != old["measurement_seed"]
                                    for r,old in zip(original[:2],refs,strict=True)):
            raise ValueError("the earlier 1,024-shot comparison does not match #659's first 512")
        for row in original[2:]:
            panels.append((dict(panel="additional 315763 comparison", sample_seed=str(row["sample_seed"])),
                           measure.ordinary(int(row["sample_seed"])),int(row["measurement_seed"])))
    screen = []
    for name, charts, exact_count, drop_a, drop_b in POLICIES:
        if (args.select and name != args.select) or (args.policy and name not in args.policy):
            continue
        plan = args.out / f"{name}.bin"
        write_plan(plan, body, charts)
        cmd = [str(args.compiler.resolve()), str(seam), str(source / "sorts.tsv"), str(body), str(plan),
               str(exact_count), hex(drop_a), hex(drop_b)]
        if args.sample_a != 1 or args.sample_b != 1:
            cmd.extend([f"--sample-a={args.sample_a}", f"--sample-b={args.sample_b}"])
        if args.mask_paid:
            cmd.append("--mask-paid")
        if args.paid_traces:
            cmd.append(f"--paid-traces={args.paid_traces}")
        log = args.out / f"{name}.log"
        if args.pack:
            compressed = save_verified(cmd, args.out / f"{name}-pack.log", args.output, measured["sha256"])
            measure.json_write(args.out / "artifact.json", dict(sha256=measured["sha256"], compressed_sha256=compressed,
                               compressed_bytes=args.output.stat().st_size, file=args.output.name))
            return
        try:
            tape, circuit, digest = capture(cmd, log, len(charts))
        except ValueError as err:
            print(name, str(err), flush=True)
            screen.append(dict(name=name, diagnostic=str(err)))
            continue
        if tape_digest(circuit, tape) != digest or circuit.counts.num_toffoli_like != 318481:
            raise ValueError("the replayed full circuit differs from the generator stream")
        active = FoldedRuntime(args.engine, circuit, scored_only=True, fuse_gray=True, extra_seams=True)
        result = evaluate(circuit, active, panels, measure, args.workers)
        for old,new in zip(refs,result[:2],strict=True):
            if any(old[key] != new[key] for key in ("input_sha256", "measurement_seed")):
                raise ValueError("the #659 samples did not match")
        if args.historical_nine:
            old_panels = result[:2]+result[-2:]
            if any(row["after"]["input_sha256"] != new["input_sha256"] for row,new in zip(original,old_panels,strict=True)):
                raise ValueError("the earlier nine-chart inputs differ")
        stock = evaluate(circuit, FoldedRuntime(args.stock, circuit, scored_only=False, fuse_gray=False),
                         panels[:2], measure, 2)
        if any(any(a[k] != b[k] for k in (*KEYS, "paid")) for a,b in zip(stock,result[:2],strict=True)):
            raise ValueError("stock and accelerated execution differ")
        report = dict(name=name, charts=charts, drop_masks=(drop_a, drop_b), ops=len(circuit), bits=circuit.num_bits,
                      width=circuit.num_qubits, sha256=digest, parent_sha256=BASE_SHA, body_sha256=BODY_SHA,
                      static_paid=circuit.counts.num_toffoli_like, reference512=sum(r["paid"] for r in refs)/512,
                      matched512=sum(r["paid"] for r in result[:2])/512,
                      value=sum(r["value"] for r in result[:2]), phase=sum(r["phase"] for r in result[:2]),
                      measurement_rng=coins, sample_strides=(args.sample_a,args.sample_b),
                      mask_paid=args.mask_paid, paid_traces=args.paid_traces)
        if args.historical_nine:
            report["historical1024"] = sum(r["paid"] for r in old_panels)/1024
        measure.json_write(args.out / f"{name}-paired.json", dict(reference=refs, observed=result, unfused=stock))
        screen.append(report)
        measure.json_write(args.out / "screen.json", screen)
        print(json.dumps(report), flush=True)
        if name == args.select:
            measure.json_write(args.out / "build.json", report)
            if args.output and tape_digest(circuit, tape, args.output) != digest:
                raise ValueError("saved KMB has a different SHA")
            if args.official:
                official_both(active, circuit, digest, args.out, args.workers, ("", "notebook-verification"), paid_limit=None)
            return
        del active, circuit, tape


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "source", "out", "reference"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--compiler", type=Path, default=WORK / "dqi-315072/compile_chart_kmb.exe")
    cli.add_argument("--stock", type=Path, default=WORK / "dqi-315072/native_gray.dll")
    cli.add_argument("--engine", type=Path, default=HERE / "native_multichart_gray.dll")
    cli.add_argument("--witnesses", type=Path)
    cli.add_argument("--workers", type=int, default=8)
    cli.add_argument("--select", choices=[p[0] for p in POLICIES])
    cli.add_argument("--policy", action="append", choices=[p[0] for p in POLICIES])
    for option in ("--sample-a", "--sample-b"):
        cli.add_argument(option, type=int, choices=(1,2,4,8), default=1)
    cli.add_argument("--output", type=Path)
    cli.add_argument("--official", action="store_true")
    cli.add_argument("--mask-paid", action="store_true")
    cli.add_argument("--historical-nine", type=Path)
    cli.add_argument("--paid-traces", type=int, choices=(1,2), default=0)
    cli.add_argument("--pack", action="store_true", help="serialize and SHA-check a previously measured policy")
    main(cli.parse_args())
