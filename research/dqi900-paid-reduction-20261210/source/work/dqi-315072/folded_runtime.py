"""Check all bytes of the full KMB, retaining just one copy of identical chart sections."""
import ctypes as ct
from dataclasses import dataclass
import hashlib
from pathlib import Path
import struct
import sys

import kickmix as km
import numpy as np
import zstandard as zstd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "full889"))
from full_tape import HEADER, MAGIC, PACKET, geometries
from score_native256 import Batch, operation_counts

_memcmp = ct.CDLL("msvcrt").memcmp
_memcmp.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_size_t]
_memcmp.restype = ct.c_int


class NativeSlice(ct.Structure):
    _fields_ = [("instructions", ct.c_size_t), ("columns", ct.c_void_p * 9), ("pure_classical", ct.c_size_t)]


@dataclass(frozen=True)
class Section:
    name: str
    sizes: tuple[int, ...]


def sections(layout, sizes):
    limits = [(0,) * 9]
    prefixes = []
    for line in layout.read_text(encoding="ascii").splitlines():
        if line.startswith("seam "):
            marker, chart, edge, *values = line.split()
            if (marker, int(chart), edge, len(values)) != (
                    "seam", len(prefixes) // 2, "BE"[len(prefixes) % 2], 9):
                raise ValueError("malformed or unordered chart markers")
            prefixes.append(tuple(map(int, values)))
    if len(prefixes) != 16:
        raise ValueError("expected the eight complete chart sections")
    limits.extend(prefixes)
    limits.append(tuple(sizes))
    result = []
    for index, (start, end) in enumerate(zip(limits, limits[1:])):
        widths = tuple(b - a for a, b in zip(start, end, strict=True))
        if widths[0] <= 0 or min(widths) < 0 or any(value % 4 for value in widths[1:]):
            raise ValueError("invalid section geometry")
        result.append(Section("seam" if index % 2 else f"between-{index // 2}", widths))
    return result


class FoldedCircuit:
    def __init__(self, tape, expected, layout, shared=None):
        digest = hashlib.sha256()
        self.register_data = {}
        self.cache = {} if shared is None else shared
        self.planes = {}
        buffer = bytearray(4 << 20)
        with tape.open("rb") as source, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(source) as reader:
            def consume(target, known=None):
                if not len(target):
                    return
                with memoryview(buffer if known is not None else target) as dest:
                    reference = ct.addressof(ct.c_uint8.from_buffer(known)) if known is not None else None
                    position = 0
                    while position < len(target):
                        width = min(len(dest) - (position if known is None else 0), len(target) - position, len(buffer))
                        with dest[(0 if known is not None else position):][:width] as chunk:
                            n = reader.readinto(chunk)
                            if not n:
                                raise EOFError("truncated physical KMB")
                            with chunk[:n] as read:
                                if reference is not None and _memcmp(
                                        ct.addressof(ct.c_uint8.from_buffer(read)), reference + position, n):
                                    raise ValueError("shared chart operands differ from their first occurrence")
                                digest.update(read)
                            position += n

            def read(size):
                data = bytearray(size)
                consume(data)
                return data

            head = HEADER.unpack(read(HEADER.size))
            if head[:3] != (MAGIC, 2, 900) or any(head[-3:]):
                raise ValueError("expected a complete 900Q version-2 circuit")
            _, _, self.num_qubits, self.num_bits, self.num_registers, self.num_ops, *_ = head
            for _ in range(self.num_registers):
                tag, size = PACKET.unpack(read(PACKET.size))
                if tag or size < 8:
                    raise ValueError("invalid register packet")
                entry = read(size)
                chars, width = struct.unpack_from("<II", entry)
                if len(entry) != 8 + chars + 4 * width:
                    raise ValueError("invalid register payload")
                reg = entry[8:8 + chars].decode("utf-8")
                addresses = struct.unpack_from(f"<{width}I", entry, 8+chars)
                self.register_data[reg] = [km.q(addr & 0x7fffffff) if addr >> 31 else km.b(addr) for addr in addresses]
            geometry = geometries(head[5:])
            self.sections = sections(layout, [geometry[i] for i in range(1, 10)])

            for kind in range(1, 10):
                if PACKET.unpack(read(PACKET.size)) != (kind, geometry[kind]):
                    raise ValueError("unexpected operand plane")
                for section in self.sections:
                    key = section.name, kind
                    storage = self.cache if section.name == "seam" else self.planes
                    size = section.sizes[kind - 1]
                    if key in storage:
                        with memoryview(storage[key]) as known:
                            if len(known) != size:
                                raise ValueError("shared chart geometry differs")
                            consume(known, known)
                    else:
                        storage[key] = read(size)
            if PACKET.unpack(read(PACKET.size)) != (10, 0) or PACKET.unpack(read(PACKET.size)) != (11, 8):
                raise ValueError("unexpected KMB footer")
            if read(8) != bytes(8) or reader.read(1) or digest.hexdigest() != expected:
                raise ValueError("incorrect complete KMB digest or footer")

        counters = np.zeros(256, dtype=np.uint64)
        self.native = (NativeSlice * len(self.sections))()
        opcodes_checked = {}
        for index, section in enumerate(self.sections):
            slice_ = self.native[index]
            slice_.instructions = section.sizes[0]
            storage = self.cache if section.name == "seam" else self.planes
            for kind, size in enumerate(section.sizes, start=1):
                data = storage[section.name, kind]
                slice_.columns[kind - 1] = ct.addressof(ct.c_uint8.from_buffer(data)) if size else None
            if section.name not in opcodes_checked:
                histogram = np.zeros(256, dtype=np.uint64)
                depth = 0
                opcodes = np.frombuffer(storage[section.name, 1], dtype=np.uint8)
                for start in range(0, len(opcodes), 1 << 20):
                    chunk = opcodes[start:start + (1 << 20)]
                    histogram += np.bincount(chunk, minlength=256).astype(np.uint64)
                    changes = np.where(chunk[ (chunk == 0x81) | (chunk == 0x01) ] == 0x81, 1, -1)
                    if len(changes):
                        delta = np.cumsum(changes)
                        if depth + delta.min() < 0:
                            raise ValueError("condition pop crosses a slice boundary")
                        depth += int(delta[-1])
                if depth:
                    raise ValueError("condition push crosses a slice boundary")
                opcodes_checked[section.name] = histogram
            counters += opcodes_checked[section.name]
            used = set(int(i) for i in np.flatnonzero(opcodes_checked[section.name]))
            slice_.pure_classical = used <= {0x01, 0x40, 0x41, 0x42, 0x81, 0xc0, 0xc1, 0xc2}
        self.counts = operation_counts(counters)

    def __len__(self):
        return self.num_ops

    def operation_statistics(self):
        return self.counts


class FoldedRuntime:
    def __init__(self, engine, circuit, scored_only=False, fuse_gray=True, extra_seams=False):
        api = ct.CDLL(str(engine.resolve()))
        self.call = api.run_slices
        ptr, size = ct.c_void_p, ct.c_size_t
        self.call.argtypes = [ptr, size, size, size, ct.c_bool, ptr, ptr, size, ptr, ptr, size, ptr, ptr, ptr, ptr, ptr, ptr]
        self.call.restype = ct.c_int
        self.circuit = circuit
        self.scored_only = scored_only
        self.seam = None
        if scored_only and fuse_gray:
            api.prepare_seam.argtypes = [ptr, ct.c_uint32, size, size]
            api.prepare_seam.restype = ptr
            self.close_seam = api.close_seam
            self.close_seam.argtypes = [ptr]
            self.close_seam.restype = None
            index = next(i for i, section in enumerate(circuit.sections) if section.name == "seam")
            section = circuit.sections[index]
            self.seam = api.prepare_seam(ct.byref(circuit.native[index]), circuit.num_bits,
                section.sizes[7] // 4, section.sizes[8] // 4)
            if not self.seam:
                raise ValueError("could not prepare exact Gray sort replay")
            if extra_seams:
                api.add_seam.argtypes = [ptr, ptr, ct.c_uint32, size, size]
                api.add_seam.restype = ct.c_int
                for i, part in enumerate(circuit.sections):
                    if part.name.startswith("seam-part"):
                        api.add_seam(self.seam, ct.byref(circuit.native[i]), circuit.num_bits,
                                     part.sizes[7] // 4, part.sizes[8] // 4)

    def __del__(self):
        if getattr(self, "seam", None):
            self.close_seam(self.seam)

    def __getattr__(self, name):
        return getattr(km, name)

    def Simulator(self, *, batch_size, debug_print, counting_operations, seed):
        if batch_size != 256 or debug_print or not counting_operations:
            raise ValueError("expected a counted 256-lane KickMix batch")
        return FoldedBatch(self, seed)


class FoldedBatch(Batch):
    def write_across_shots(self, rows, data):
        if isinstance(data, PackedMask):
            ids = np.fromiter((row.id for row in rows), dtype="<u4", count=len(rows))
            if type(rows[0]) is not km.b or len(rows) != len(data.words) or km.b in self.inputs:
                raise ValueError("packed-mask interface differs from the KMB register")
            self.inputs[km.b] = ids, data.words
        else:
            super().write_across_shots(rows, data)

    def do(self, circuit):
        if circuit is not self.runtime.circuit:
            raise ValueError("wrong circuit for native replay")
        q_ids, q_in = self.inputs[km.q]
        b_ids, b_in = self.inputs[km.b]
        self.q = np.empty((circuit.num_qubits, 32), dtype=np.uint8)
        self.b = np.empty((len(b_ids), 32), dtype=np.uint8)
        self.phase = np.empty(32, dtype=np.uint8)
        counts = np.empty(256, dtype=np.uint64)
        ptr = lambda data: data.ctypes.data
        status = self.runtime.call(circuit.native, len(circuit.sections), circuit.num_qubits,
            circuit.num_bits, self.runtime.scored_only, self.runtime.seam, ptr(self.seed), len(q_ids), ptr(q_ids), ptr(q_in), len(b_ids),
            ptr(b_ids), ptr(b_in), ptr(self.q), ptr(self.b), ptr(self.phase), ptr(counts))
        if status:
            raise RuntimeError(f"native slice replay returned {status}")
        self.counts = operation_counts(counts)


class PackedMask:
    def __init__(self, inputs, degree):
        if inputs.shape != (256, 4095) or degree != 12:
            raise ValueError("unexpected DQI public masks")
        transposed = np.ascontiguousarray(inputs.T, dtype=np.uint16)
        scratch = np.empty_like(transposed)
        result = np.empty((4095, degree, 32), dtype=np.uint8)
        for bit in range(degree):
            np.right_shift(transposed, bit, out=scratch)
            np.bitwise_and(scratch, 1, out=scratch)
            result[:, bit] = np.packbits(scratch, axis=1, bitorder="little")
        self.words = result.reshape(-1, 32)
