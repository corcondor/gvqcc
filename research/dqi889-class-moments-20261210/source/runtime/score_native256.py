"""Use KickMix's native 256-lane simulator via ctypes, which releases the GIL."""

import ctypes as ct
import struct
import kickmix as km
import numpy as np
from full_tape import raw_tape


FAMILIES = {0x00: 'NEG', 0x01: 'POP_CONDITION', 0x10: 'Z', 0x11: 'X', 0x12: 'R',
            0x20: 'CZ', 0x21: 'CX', 0x22: 'SWAP', 0x30: 'CCZ', 0x31: 'CCX',
            0x32: 'CSWAP', 0x40: 'BIT_STORE0', 0x41: 'BIT_STORE1', 0x42: 'BIT_INVERT',
            0x50: 'HMR', 0x81: 'PUSH_CONDITION'}


class OperationCounts(dict):
    @property
    def num_toffoli_like(self):
        return self.get('CCX', 0) + self.get('CCZ', 0) + self.get('CSWAP', 0)


def operation_counts(raw_counts):
    counts = OperationCounts()
    for code in np.flatnonzero(raw_counts):
        name = FAMILIES[int(code) if code == 0x81 else int(code) & 0x7F]
        counts[name] = counts.get(name, 0) + int(raw_counts[code])
    return counts


class TapeShape:
    """Register and opcode metadata from the same raw stream supplied to the core."""

    def __init__(self, path, member=None):
        self.register_data = {}
        with raw_tape(path, member) as stream:
            magic, version, self.num_qubits, self.num_bits, self.num_registers, self.num_ops, *rest = struct.unpack(
                '<16s4I9Q', stream.read(104))
            assert magic.hex() == 'd750c7d5c329d326e3cc9f6834f2b8bf' and version == 2 and rest[5:] == [0, 0, 0]
            for _ in range(self.num_registers):
                kind, length, name_bytes, wires = struct.unpack('<QQII', stream.read(24))
                assert kind == 0 and length == 8 + name_bytes + wires * 4
                name = stream.read(name_bytes).decode('utf-8')
                addresses = struct.unpack(f'<{wires}I', stream.read(wires * 4))
                self.register_data[name] = [km.q(address & 0x7fffffff) if address >> 31 else km.b(address)
                                            for address in addresses]
            assert struct.unpack('<QQ', stream.read(16)) == (1, self.num_ops)
            raw = np.zeros(256, dtype=np.int64)
            for start in range(0, self.num_ops, 1 << 22):
                length = min(1 << 22, self.num_ops - start)
                segment = stream.read(length)
                assert len(segment) == length
                raw += np.bincount(np.frombuffer(segment, dtype=np.uint8), minlength=256)
            self.counts = operation_counts(raw)

    def __len__(self):
        return self.num_ops

    def operation_statistics(self):
        return self.counts


class Runtime:
    def __init__(self, library, path, circuit, expected, member=None):
        self.api = ct.CDLL(str(library.resolve()))
        self.api.open_kmb.argtypes = [ct.c_wchar_p, ct.c_uint64, ct.c_uint64, ct.c_uint64]
        self.api.open_kmb.restype = ct.c_void_p
        self.api.close_kmb.argtypes = [ct.c_void_p]
        self.api.close_kmb.restype = None
        ptr = ct.c_void_p
        self.api.run_batch.argtypes = [ptr, ptr, ct.c_size_t, ptr, ptr, ct.c_size_t, ptr, ptr, ptr, ptr, ptr, ptr]
        self.api.run_batch.restype = ct.c_int
        self.circuit = circuit

        def read_tape(pathname):
            return self.api.open_kmb(pathname, circuit.num_qubits, circuit.num_bits, len(circuit))

        if path.suffix.casefold() in ('.zip', '.zst'):
            from kmb_zip_stream import via_local_pipe

            self.tape, receipt = via_local_pipe('send', read_tape, path, member)
            assert receipt['sha256'] == expected
        else:
            self.tape = read_tape(str(path.resolve()))
        if not self.tape:
            raise ValueError('native core could not read the pinned KMB')

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.api.close_kmb(self.tape)
        self.tape = None

    def __getattr__(self, attr):
        return getattr(km, attr)

    def Simulator(self, *, batch_size, debug_print, counting_operations, seed):
        assert batch_size == 256 and not debug_print and counting_operations
        return Batch(self, seed)


class Batch:
    def __init__(self, runtime, seed):
        self.runtime = runtime
        self.seed = np.frombuffer(seed.to_bytes(32, 'little'), dtype='<u4')
        self.inputs = {}

    def use_same_registers_as(self, circuit):
        assert circuit is self.runtime.circuit

    def write_across_shots(self, rows, data):
        kind = type(rows[0])
        assert kind in (km.q, km.b) and kind not in self.inputs and data.shape == (len(rows), 256)
        ids = np.fromiter((row.id for row in rows), dtype='<u4', count=len(rows))
        self.inputs[kind] = ids, np.ascontiguousarray(np.packbits(data, axis=1, bitorder='little'))

    def do(self, circuit):
        assert circuit is self.runtime.circuit
        q_ids, q_in = self.inputs[km.q]
        b_ids, b_in = self.inputs[km.b]
        self.q = np.empty((circuit.num_qubits, 32), dtype=np.uint8)
        self.b = np.empty((len(b_ids), 32), dtype=np.uint8)
        self.phase = np.empty(32, dtype=np.uint8)
        raw_counts = np.empty(256, dtype=np.uint64)
        ptr = lambda arr: arr.ctypes.data
        status = self.runtime.api.run_batch(self.runtime.tape, ptr(self.seed), len(q_ids), ptr(q_ids),
            ptr(q_in), len(b_ids), ptr(b_ids), ptr(b_in), ptr(self.q), ptr(self.b), ptr(self.phase), ptr(raw_counts))
        if status != 0:
            raise RuntimeError(f'native 256-lane replay failed with status {status}')
        self.counts = operation_counts(raw_counts)

    def read_across_shots(self, rows):
        kind = type(rows[0])
        ids = np.fromiter((row.id for row in rows), dtype='<u4', count=len(rows))
        if kind is km.q:
            packed = self.q[ids]
        else:
            assert kind is km.b and np.array_equal(ids, self.inputs[kind][0])
            packed = self.b
        return np.unpackbits(packed, axis=1, bitorder='little').view(np.bool_)

    def read_phase_flipped_across_shots(self):
        return np.unpackbits(self.phase, bitorder='little').view(np.bool_)

    def operation_statistics(self):
        return self.counts
