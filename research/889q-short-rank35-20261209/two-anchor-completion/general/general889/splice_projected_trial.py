"""Build a full 2abc4bb8 short-arm trial from native projected-phase fragments."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
from array import array
import sys

import numpy as np
import zstandard as zstd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full889"))
from full_tape import CHUNK, HEADER, MAGIC, MASK_SIZE, PACKET, PROJECT, geometries, opcode_shapes
from kmb_sections import Tape
from transport_mask import instructions

PARENT = "2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e"
SHORT_GUARD = 177915679
SHORT_END = 179492671
SLOTS = (0, 1, 1, 1, 2, 2, 3, 4, 5)


def frame(classical_bits):
    forward = defaultdict(array_zero)
    forward[1] = array("B")
    inverse_items = []
    for code, target, control in instructions(127, 3125):
        if control >= MASK_SIZE:
            control += classical_bits - MASK_SIZE
        if code == 0x90:
            forward[7].append(target)
        elif code == 0xC2:
            if target >= MASK_SIZE:
                target += classical_bits - MASK_SIZE
            forward[8].append(target)
            inverse_items.append((target, control))
        else:
            raise ValueError("unexpected frame opcode")
        forward[1].append(code)
        forward[9].append(control)
    reverse = defaultdict(array_zero)
    reverse[1] = array("B")
    for target, control in reversed(inverse_items):
        reverse[1].append(0xC2)
        reverse[8].append(target)
        reverse[9].append(control)
    return frame_bytes(forward), frame_bytes(reverse)


def array_zero():
    return array("I")


def frame_bytes(planes):
    data = {tag: (bytes(words) if tag == 1 else words.tobytes()) for tag, words in planes.items()}
    return data, opcode_shapes(np.frombuffer(data[1], dtype="u1"))


class Fragment:
    def __init__(self, path):
        self.path = path
        self.planes = {}
        with path.open("rb") as stream:
            header = HEADER.unpack(stream.read(HEADER.size))
            if header[:5] != (MAGIC, 2, 889, MASK_SIZE, 4165):
                raise ValueError(f"unexpected fragment ABI for {path.name}")
            self.counts = np.array(header[5:], dtype="i8")
            sizes = geometries(self.counts)
            while header_bytes := stream.read(PACKET.size):
                tag, length = PACKET.unpack(header_bytes)
                if 1 <= tag <= 9:
                    if length != sizes[tag] or tag in self.planes:
                        raise ValueError(f"fragment plane {tag} disagrees with its header")
                    self.planes[tag] = (stream.tell(), length)
                stream.seek(length, 1)
        if sorted(self.planes) != list(range(1, 10)):
            raise ValueError(f"incomplete fragment {path.name}")

    def emit(self, tag, out):
        offset, length = self.planes[tag]
        with self.path.open("rb") as stream:
            stream.seek(offset)
            while length:
                data = stream.read(min(length, CHUNK))
                if not data:
                    raise EOFError(self.path)
                out(data)
                length -= len(data)


def build(parent, fragments, destination):
    with parent.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != PARENT:
            raise ValueError("wrong 2abc4bb8 parent hash")
    tape = Tape(parent)
    if (tape.q, tape.b, tape.nreg, tape.counts[0]) != (889, 220480, 4165, 179493552):
        raise ValueError("wrong parent interface")
    start = tape.cursor(SHORT_GUARD + 1)
    stop = tape.cursor(SHORT_END)
    if (tape.ops[SHORT_GUARD], tape.ops[SHORT_END], tape.stream(9)[start[5] - 1]) != (129, 1, PROJECT):
        raise ValueError("short-arm boundary or selection bit changed")
    if stop[1] - start[1] != 8394:
        raise ValueError("short-arm paid count changed")
    entry, exit_frame = frame(tape.b)
    added = sum((f.counts for f in fragments), entry[1] + exit_frame[1])
    deleted = np.array([stop[i]-start[i] for i in range(6)] + [0, 0, 0])
    counts = np.array(tape.counts) - deleted + added
    size = geometries(counts)
    digest = hashlib.sha256()
    pending = destination.with_name(destination.name + ".partial")
    if destination.exists():
        raise FileExistsError(destination)

    def copy_parent(out, begin, end):
        for offset in range(begin, end, CHUNK):
            out(tape.data[offset:min(offset+CHUNK, end)])

    with pending.open("xb") as raw, zstd.ZstdCompressor(level=3, threads=3).stream_writer(raw, closefd=False) as stream:
        def emit(data):
            digest.update(data)
            stream.write(data)

        emit(HEADER.pack(MAGIC, 2, 889, tape.b + 24, tape.nreg, *counts))
        copy_parent(emit, HEADER.size, tape.packets[1][0]-PACKET.size)
        for tag, slot in enumerate(SLOTS, 1):
            offset, old_size = tape.packets[tag]
            stride = 1 if tag == 1 else 4
            emit(PACKET.pack(tag, int(size[tag])))
            copy_parent(emit, offset, offset+stride*start[slot])
            emit(entry[0].get(tag, b""))
            for fragment in fragments:
                fragment.emit(tag, emit)
            emit(exit_frame[0].get(tag, b""))
            copy_parent(emit, offset+stride*stop[slot], offset+old_size)
        offset, _ = tape.packets[10]
        copy_parent(emit, offset-PACKET.size, len(tape.data))
    pending.replace(destination)
    return dict(parent_sha256=PARENT, sha256=digest.hexdigest(), qubits=889,
                classical_bits=tape.b+24, instructions=int(counts[0]),
                old_short_paid=int(deleted[1]), new_short_paid=int(added[1]),
                prefix=SHORT_GUARD+1, suffix=SHORT_END,
                fragments=[part.path.name for part in fragments])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("fragments", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    markers = [args.fragments / f"mark-{n:04d}.kmb" for n in range(0, 4095, 128)]
    paths = [args.fragments / "decode.kmb", *markers, args.fragments / "undo-decode.kmb"]
    receipt = build(args.parent, [Fragment(path) for path in paths], args.output)
    args.receipt.write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(receipt), flush=True)
