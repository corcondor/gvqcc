"""Measure compact, full-circuit builds of the pinned 315,792-paid decoder."""
import argparse
from contextlib import redirect_stdout
from importlib.metadata import version
import hashlib
import json
import mmap
from pathlib import Path
import re
import struct
import subprocess
import sys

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
    from replay659 import Circuit, Piece

    tape = None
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
    return tape, Circuit(tape, pieces, {}, tape.num_bits), digest.hexdigest()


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
    coins = check_coins(args.stock, args.engine)
    args.out.mkdir(parents=True, exist_ok=True)
    refs = measure.read_lines(args.reference)[:2]
    paired = [(dict(panel="315.792k shared input", sample_seed=r["sample_seed"]),
               measure.ordinary(int(r["sample_seed"])), int(r["measurement_seed"])) for r in refs]
    panels = paired + list(comparisons())
    screen = []
    for name, charts, exact_count, drop_a, drop_b in POLICIES:
        plan = args.out / f"{name}.bin"
        write_plan(plan, body, charts)
        cmd = [str(args.compiler.resolve()), str(seam), str(source / "sorts.tsv"), str(body), str(plan),
               str(exact_count), hex(drop_a), hex(drop_b)]
        log = args.out / f"{name}.log"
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
        stock = evaluate(circuit, FoldedRuntime(args.stock, circuit, scored_only=False, fuse_gray=False),
                         panels[:2], measure, 2)
        if any(any(a[k] != b[k] for k in (*KEYS, "paid")) for a,b in zip(stock,result[:2],strict=True)):
            raise ValueError("stock and accelerated execution differ")
        report = dict(name=name, charts=charts, drop_masks=(drop_a, drop_b), ops=len(circuit), bits=circuit.num_bits,
                      width=circuit.num_qubits, sha256=digest, parent_sha256=BASE_SHA, body_sha256=BODY_SHA,
                      static_paid=circuit.counts.num_toffoli_like, reference512=sum(r["paid"] for r in refs)/512,
                      matched512=sum(r["paid"] for r in result[:2])/512,
                      value=sum(r["value"] for r in result[:2]), phase=sum(r["phase"] for r in result[:2]),
                      measurement_rng=coins)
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
    cli.add_argument("--output", type=Path)
    cli.add_argument("--official", action="store_true")
    main(cli.parse_args())
