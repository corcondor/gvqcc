"""Compose the measured signed-only decoder delta on the SHA-pinned parent."""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
from struct import Struct
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import zstandard as zstd


PACKET = Struct("<QQ")
SPLICE = Struct("<QQQ")
COUNTS = np.array([[1, 4 * (op >> 4 & 3 == 3), 4 * (op >> 4 & 3 == 3),
                    4 * (op >> 4 & 3 == 3), 4 * (op >> 4 & 3 == 2), 4 * (op >> 4 & 3 == 2),
                    4 * (op >> 4 & 3 == 1), 4 * bool(op & 64), 4 * bool(op & 128)]
                   for op in range(256)], dtype=np.int64)


def sections(archive, plane):
    with archive.open(f"plane-{plane}.bin") as stream:
        while header := stream.read(SPLICE.size):
            begin, end, length = SPLICE.unpack(header)
            data = stream.read(length)
            if begin > end or len(data) != length:
                raise ValueError("Invalid plane splice")
            yield begin, end, data


def counts(data):
    return np.bincount(np.frombuffer(data, dtype=np.uint8), minlength=256) @ COUNTS


def positions(parent, bounds):
    with parent.open("rb") as file, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(file) as raw:
        raw.read(104)
        tag, size = PACKET.unpack(raw.read(PACKET.size))
        while not tag:
            raw.read(size)
            tag, size = PACKET.unpack(raw.read(PACKET.size))
        if tag != 1 or max(bounds) > size:
            raise ValueError("Unexpected parent opcode plane")
        cursor, offsets = 0, np.zeros(9, dtype=np.int64)
        result = {}
        for limit in sorted(bounds):
            while cursor < limit:
                data = raw.read(min(limit - cursor, 4 << 20))
                if not data:
                    raise ValueError("Truncated parent opcode plane")
                offsets += counts(data)
                cursor += len(data)
            result[limit] = tuple(map(int, offsets))
        return result


def edits(archive, ops, offsets):
    streams = [iter(sections(archive, tag)) for tag in range(2, 10)]
    for begin, end, opcodes in ops:
        replacement = [opcodes]
        for tag, (stream, size) in enumerate(zip(streams, counts(opcodes)[1:], strict=True), 1):
            left, right = offsets[begin][tag], offsets[end][tag]
            if left == right and not size:
                replacement.append(b"")
                continue
            a, b, data = next(stream)
            if (a, b, len(data)) != (left, right, size):
                raise ValueError("Operand planes do not match the opcode splice")
            replacement.append(data)
        yield (begin, end), replacement
    if any(next(stream, None) for stream in streams):
        raise ValueError("Unmatched operand splices")


def compose(parent, full, guarded, build, target, applier):
    with ZipFile(full) as left, ZipFile(guarded) as right:
        full_manifest = json.loads(left.read("manifest.json"))
        guarded_manifest = json.loads(right.read("manifest.json"))
        if full_manifest["parent_sha256"] != guarded_manifest["parent_sha256"]:
            raise ValueError("Splices refer to different parent circuits")
        old_ops, guarded_ops = list(sections(left, 1)), list(sections(right, 1))
        bounds = {p for a, b, _ in [*old_ops, *guarded_ops] for p in (a, b)}
        geometry = positions(parent, bounds)
        exact = dict(edits(left, old_ops, geometry))
        projected = dict(edits(right, guarded_ops, geometry))
        flag = {where: block for where, block in projected.items() if where not in exact}
        if len(flag) != 25:
            raise ValueError("Expected one flag replacement and 24 captured measurement slots")
        sizes = {key: int(value) for key, value in full_manifest["sizes"].items()}
        for (begin, end), block in flag.items():
            for j, data in enumerate(block):
                sizes[str(j + 1)] += len(data) - geometry[end][j] + geometry[begin][j]
        manifest = dict(build, sizes=sizes, parent_sha256=full_manifest["parent_sha256"])
        if sizes["1"] != manifest["instructions"] or manifest["width"] != full_manifest["width"]:
            raise ValueError("Composed geometry differs from the measured candidate")
        all_edits = sorted((exact | flag).items())
        if any(a[1] > b[0] for (a, _), (b, _) in zip(all_edits, all_edits[1:])):
            raise ValueError("The delta contains overlapping replacements")
        with ZipFile(target, "x", compression=ZIP_DEFLATED) as output:
            output.writestr("manifest.json", json.dumps(manifest, indent=2) + "\n")
            for j in range(9):
                with output.open(f"plane-{j+1}.bin", "w") as stream:
                    for (begin, end), block in all_edits:
                        a, b, data = geometry[begin][j], geometry[end][j], block[j]
                        if a != b or data:
                            stream.write(SPLICE.pack(a, b, len(data)))
                            stream.write(data)
            output.write(applier, "apply_delta.py")
    spec = spec_from_file_location("verified_delta", applier)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    with ZipFile(target) as archive, parent.open("rb") as compressed:
        with zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(compressed) as raw:
            if module.apply_delta(raw, lambda data: None, archive) != build["sha256"]:
                raise ValueError("The independently reconstructed KMB SHA differs")
    print(build["sha256"], target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "full", "guarded", "build", "target", "applier"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    compose(args.parent, args.full, args.guarded, json.loads(args.build.read_text(encoding="utf-8")),
            args.target, args.applier)
