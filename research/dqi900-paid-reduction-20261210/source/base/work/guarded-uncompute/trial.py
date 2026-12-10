"""Build and compare the pinned da44e560 tape and its measurement uncompute variant."""

import argparse
import ctypes as ct
import gc
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from uuid import uuid4

import kickmix as km
import numpy as np
import zstandard as zstd

sys.path.insert(0, str(Path(__file__).resolve().parent / "prior"))
import full_tape as ft
from kmb_zip_stream import canonical_sha256, win_api

DA_SHA = "da44e5600d2cc79fc386edea3e1a991177b4c54167232841742fe8646ae38cec"
PANEL_SHA = "bb9a6f5fcd7adbc2f4aa809d2601c34ff803abd3d5bae0d340dc0653d8350992"
RAW_CBIT = 269632
QIN = 840
BIN = 49140
PACKED_LANES = 8
LANES = PACKED_LANES * 8


def emit_tape(parent, kernel, sink, route_extension=()):
    """Use the original streamed splice, including its pinned routing and bit map."""
    counts, prefix, omit, tail_at = ft.scan_parent(parent, None)
    planes, kernel_counts, bits = ft.remap_kernel(kernel)
    before, nb = ft.router(True)
    if route_extension:
        extra, added = ft.branch_fragment(route_extension)
        before = [a + b for a, b in zip(before, extra, strict=True)]
        nb += added
    push, npush = ft.branch_fragment([(129, None, ft.PROJECT)])
    close, nc = ft.branch_fragment(
        [(1, None, None)]
        + [(64, bit, None) for bit in range(ft.PARENT_CLEAR_START, ft.BASE_BITS)]
    )
    new_counts = counts - omit + kernel_counts + nb + npush + nc
    old_sizes, omit_sizes, new_sizes = map(ft.geometries, (counts, omit, new_counts))
    digest = hashlib.sha256()

    def write(data):
        for start in range(0, len(data), ft.CHUNK):
            part = data[start:start + ft.CHUNK]
            sink(part)
            digest.update(part)

    with ft.raw_tape(parent) as source:
        reader = ft.Reader(source)
        reader.read(ft.HEADER.size)
        write(ft.HEADER.pack(ft.MAGIC, 2, 889, bits, 4165, *new_counts))
        for _ in range(4165):
            length = reader.packet(0)
            write(ft.PACKET.pack(0, length))
            write(reader.read(length))
        for kind in range(1, 10):
            reader.packet(kind, old_sizes[kind])
            write(ft.PACKET.pack(kind, new_sizes[kind]))
            reader.transfer(prefix[kind], write)
            write(before[kind - 1])
            reader.transfer(old_sizes[kind] - prefix[kind] - omit_sizes[kind], write)
            reader.transfer(omit_sizes[kind])
            write(push[kind - 1])
            write(planes[kind - 1])
            write(close[kind - 1])
        for kind in (10, 11):
            length = reader.packet(kind)
            write(ft.PACKET.pack(kind, length))
            write(reader.read(length))
        if reader.done() != ft.BASE_SHA:
            raise ValueError("parent changed during the splice")
    return dict(
        sha256=digest.hexdigest(), parent_sha256=ft.BASE_SHA, width=889,
        instructions=int(new_counts[0]), classical_bits=bits,
        short_paid=int(kernel_counts[1]), source_tail_start=tail_at,
    )


def serve_pipe(address, parent, kernel):
    from ctypes import wintypes

    api = win_api()
    pipe = api.CreateNamedPipeW(address, 2, 8, 1, ft.CHUNK, ft.CHUNK, 5000, None)
    if pipe == ct.c_void_p(-1).value:
        raise ct.WinError(ct.get_last_error())
    count = wintypes.DWORD()
    try:
        print("ready", flush=True)
        if not api.ConnectNamedPipe(pipe, None) and ct.get_last_error() != 535:
            raise ct.WinError(ct.get_last_error())

        def send(data):
            if not api.WriteFile(pipe, ct.c_char_p(data), len(data), ct.byref(count), None):
                raise ct.WinError(ct.get_last_error())
            if count.value != len(data):
                raise OSError("short KMB pipe write")

        receipt = emit_tape(parent, kernel, send)
        if not api.FlushFileBuffers(pipe):
            raise ct.WinError(ct.get_last_error())
    finally:
        api.DisconnectNamedPipe(pipe)
        api.CloseHandle(pipe)
    print(json.dumps(receipt), flush=True)


def load_stock(parent, kernel):
    address = r"\\.\pipe\gvqcc-uncompute-" + uuid4().hex
    command = [sys.executable, "-B", str(Path(__file__).resolve()), "pipe",
               address, str(parent.resolve()), str(kernel.resolve())]
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True,
                          creationflags=subprocess.CREATE_NO_WINDOW) as child:
        try:
            if child.stdout.readline().strip() != "ready":
                raise OSError("uncompute KMB stream did not initialize")
            circuit = km.Circuit.from_file(address, format="kmb")
            receipt, _ = child.communicate()
            if child.returncode:
                raise OSError(f"uncompute KMB stream failed ({child.returncode})")
        finally:
            if child.poll() is None:
                child.terminate()
                child.wait()
    receipt = json.loads(receipt)
    if (receipt["width"], receipt["classical_bits"], receipt["instructions"]) != (
        circuit.num_qubits, circuit.num_bits, len(circuit)
    ):
        raise ValueError("KickMix parsed different KMB dimensions")
    return circuit, receipt


def materialize(parent, kernel, output, route_extension=()):
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=output.parent) as directory:
        temp = Path(directory) / "tape.kmb.zst"
        compress = zstd.ZstdCompressor(level=3)
        with temp.open("xb") as file, compress.stream_writer(file) as stream:
            receipt = emit_tape(parent, kernel, stream.write, route_extension)
        os.link(temp, output)
    return receipt


def unpack_rows(data, width):
    array = np.frombuffer(data, dtype=np.uint8).reshape(width, PACKED_LANES)
    return np.unpackbits(array, axis=1, bitorder="little").view(np.bool_)


def read_panel(path):
    row_bytes = (QIN + BIN) * PACKED_LANES
    all_bytes = path.read_bytes()
    if hashlib.sha256(all_bytes).hexdigest() != PANEL_SHA:
        raise ValueError("published da44e560 512-shot panel SHA-256 mismatch")
    with path.open("rb") as panel:
        while header := panel.read(16):
            seed, truth = struct.unpack("<QQ", header)
            data = panel.read(row_bytes)
            if len(data) != row_bytes:
                raise ValueError("truncated original input panel")
            yield seed, truth.to_bytes(PACKED_LANES, "little"), data


def mask(values):
    return int.from_bytes(np.packbits(values, bitorder="little").tobytes(), "little")


def stock_panel(circuit, panel, label):
    input_qubits = km.array([km.q(i) for i in range(QIN)])
    public_bits = km.array([km.b(i) for i in range(BIN)])
    scratch = km.array([km.q(i) for i in range(QIN, circuit.num_qubits)])
    measurement = km.array([km.b(RAW_CBIT)]) if circuit.num_bits > RAW_CBIT else None
    rows = []
    for index, (seed, truth, data) in enumerate(panel):
        input_s = unpack_rows(data[:QIN * PACKED_LANES], QIN)
        input_m = unpack_rows(data[QIN * PACKED_LANES:], BIN)
        sim = km.Simulator(batch_size=LANES, debug_print=False,
                           counting_operations=True, seed=seed)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(input_qubits, input_s)
        sim.write_across_shots(public_bits, input_m)
        sim.do(circuit)
        phase = mask(sim.read_phase_flipped_across_shots())
        expected = int.from_bytes(truth, "little")
        counts = dict(sim.operation_statistics())
        row = dict(
            batch=index, measurement_seed=seed, phase_bits=phase,
            expected_phase_bits=expected, phase_errors=phase ^ expected,
            syndrome_errors=mask((sim.read_across_shots(input_qubits) != input_s).any(axis=0)),
            ancilla_errors=mask(sim.read_across_shots(scratch).any(axis=0)),
            public_mask_errors=mask((sim.read_across_shots(public_bits) != input_m).any(axis=0)),
            new_classical_bit=0 if measurement is None
            else mask(sim.read_across_shots(measurement)[0]),
            paid=sum(counts.get(gate, 0) for gate in ("CCX", "CCZ", "CSWAP")),
            hmr=counts.get("HMR", 0),
        )
        rows.append(row)
        print(label, index + 1, f"phase errors={row['phase_errors'].bit_count()}",
              f"paid={row['paid']}", flush=True)
    return rows


def first_salt_batches(circuit, sha):
    from measure import match_interface, ordinary, raw_batch, seed_pairs

    wires = match_interface(circuit)
    receipts = {}
    for salt in ("", "notebook-verification"):
        _, sample, measurement = seed_pairs(sha, salt, batches=1)[0]
        result = raw_batch(km, circuit, wires, *ordinary(sample), measurement, stock=True)
        receipts[salt or "default"] = dict(
            shots=256, sample_seed=str(sample), measurement_seed=str(measurement), **result
        )
        print("candidate SHA first batch", repr(salt), f"phase={result['phase']}",
              f"value={result['value']}", f"paid={result['paid']}", flush=True)
    return receipts


def compare(parent, baseline, candidate, panel_path, output, salt_smoke, baseline_receipt):
    panel = list(read_panel(panel_path))
    if baseline_receipt is None:
        circuit, original = load_stock(parent, baseline)
        if original["sha256"] != DA_SHA or original["short_paid"] != 8060:
            raise ValueError("unmodified full KMB did not reproduce da44e560")
        original["canonical_sha256"] = canonical_sha256(circuit)
        if original["canonical_sha256"] != DA_SHA:
            raise ValueError("stock KickMix did not round-trip da44e560")
        print("baseline verified", original["sha256"], flush=True)
        old = stock_panel(circuit, panel, "baseline")
        del circuit
        gc.collect()
    else:
        saved = json.loads(baseline_receipt.read_text(encoding="utf-8"))
        original = saved["baseline"]
        old = original.pop("batches")
        if (saved["paired_panel_sha256"] != PANEL_SHA
            or original["sha256"] != DA_SHA or original["canonical_sha256"] != DA_SHA
            or original["short_paid"] != 8060 or len(old) != len(panel)
            or any(
                row["measurement_seed"] != seed
                or row["expected_phase_bits"] != int.from_bytes(truth, "little")
                for row, (seed, truth, _) in zip(old, panel, strict=True)
            )):
            raise ValueError("saved baseline did not match the pinned paired run")
        print("using the verified stock KickMix baseline receipt", flush=True)

    circuit, updated = load_stock(parent, candidate)
    updated["canonical_sha256"] = canonical_sha256(circuit)
    if updated["canonical_sha256"] != updated["sha256"]:
        raise ValueError("stock KickMix did not round-trip the candidate")
    print("candidate verified", updated["sha256"], flush=True)
    new = stock_panel(circuit, panel, "candidate")
    result = dict(
        status="RESEARCH_NOT_ADOPTED", engine=f"stock KickMix {version('kickmix')}",
        paired_panel_sha256=PANEL_SHA, shots=len(panel) * LANES,
        baseline=original, candidate=updated,
    )
    for key, rows in (("baseline", old), ("candidate", new)):
        result[key]["paired"] = dict(
            average_paid=sum(r["paid"] for r in rows) / result["shots"],
            total_paid=sum(r["paid"] for r in rows),
            **{field: sum(r[field].bit_count() for r in rows) for field in (
                "phase_errors", "syndrome_errors", "ancilla_errors",
                "public_mask_errors", "new_classical_bit",
            )},
        )
        result[key]["batches"] = rows
    result["paired_comparison"] = dict(
        phase_mismatches=sum((a["phase_bits"] ^ b["phase_bits"]).bit_count()
                             for a, b in zip(old, new, strict=True)),
        old_errors_fixed=sum((a["phase_errors"] & ~b["phase_errors"]).bit_count()
                             for a, b in zip(old, new, strict=True)),
        new_errors=sum((b["phase_errors"] & ~a["phase_errors"]).bit_count()
                       for a, b in zip(old, new, strict=True)),
        total_paid_saved=sum(a["paid"] - b["paid"] for a, b in zip(old, new, strict=True)),
        added_hmr=sum(b["hmr"] - a["hmr"] for a, b in zip(old, new, strict=True)),
    )
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if salt_smoke:
        result["candidate_first_official_input_batches"] = first_salt_batches(circuit, updated["sha256"])
        output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: result[k] for k in ("shots", "paired_comparison")}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    pipe = commands.add_parser("pipe")
    pipe.add_argument("address")
    materialize_cmd = commands.add_parser("materialize")
    materialize_cmd.add_argument("output", type=Path)
    replay = commands.add_parser("compare")
    replay.add_argument("baseline", type=Path)
    replay.add_argument("panel", type=Path)
    replay.add_argument("receipt", type=Path)
    replay.add_argument("--salt-smoke", action="store_true")
    replay.add_argument("--baseline-receipt", type=Path)
    for command in (pipe, materialize_cmd, replay):
        command.add_argument("parent", type=Path)
        command.add_argument("kernel", type=Path)
    args = parser.parse_args()
    if args.command == "pipe":
        serve_pipe(args.address, args.parent, args.kernel)
    elif args.command == "materialize":
        print(json.dumps(materialize(args.parent, args.kernel, args.output)))
    else:
        compare(args.parent, args.baseline, args.kernel, args.panel,
                args.receipt, args.salt_smoke, args.baseline_receipt)


if __name__ == "__main__":
    main()
