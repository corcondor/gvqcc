"""Build the full rank-completion KMB from the SHA-pinned f8108a0e tape."""
import argparse
from contextlib import ExitStack, contextmanager
import hashlib
import json
from pathlib import Path
import struct
import zipfile

import numpy as np
import zstandard as zstd


MAGIC = bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
HEADER = struct.Struct('<16s4I9Q')
PACKET = struct.Struct('<QQ')
BASE_SHA = 'f8108a0ef6f740587aa88ce6686424d97cf28399a8fa4a74080d778c697579f6'
BASE_MEMBER = 'circuit/DQI_889Q_f8108a0e.kmb.zst'
BASE_BITS = 218799
PROJECT = 217934
ORIGINAL_OTHER = 217918
ORIGINAL_FULL = 217917
ROUTE_PC = 53147374
PARENT_CLEAR_START = 217919
OLD_PROJECTION = 354663  # inline emitter; standalone test wrapper adds two operations
OLD_SINGLETON = 1283593
OLD_TAIL = 2 + OLD_PROJECTION + OLD_SINGLETON + BASE_BITS - PARENT_CLEAR_START
MASK_SIZE = 49140
CHUNK = 1 << 20
# Spread six fixed controls across the public mask. They do not depend on
# the syndrome, the measurement seed, or any verification outcomes.
RESCUE_CONTROLS = (49139, 49037, 48842, 48719, 48601, 48412)


@contextmanager
def raw_tape(path, member=None):
    with ExitStack() as stack:
        if path.suffix.lower() == '.zip':
            source = stack.enter_context(zipfile.ZipFile(path))
            if not member:
                member = BASE_MEMBER
            source = stack.enter_context(source.open(member))
            compressed = member.endswith('.zst')
        else:
            source = stack.enter_context(path.open('rb'))
            compressed = path.suffix.lower() == '.zst'
        if compressed:
            source = stack.enter_context(zstd.ZstdDecompressor().stream_reader(source, read_across_frames=True))
        yield source


class Reader:
    def __init__(self, source):
        self.source = source
        self.sha = hashlib.sha256()
        self.size = 0

    def read(self, n):
        value = self.source.read(n)
        while len(value) < n:
            segment = self.source.read(n - len(value))
            if not segment:
                raise ValueError('truncated KMB')
            value += segment
        self.sha.update(value)
        self.size += n
        return value

    def transfer(self, n, write=None):
        while n:
            chunk = self.read(min(n, CHUNK))
            if write:
                write(chunk)
            n -= len(chunk)

    def packet(self, expected=None, count=None):
        kind, size = PACKET.unpack(self.read(PACKET.size))
        if (expected is not None and kind != expected) or (count is not None and size != count):
            raise ValueError(f'unexpected packet {kind} with payload {size}')
        return size

    def done(self):
        if self.source.read(1):
            raise ValueError('extra bytes after KMB footer')
        return self.sha.hexdigest()


def geometries(counts):
    n, x3, x2, x1, b0, bc, a, p, tags = counts
    if a or p or tags:
        raise ValueError('unexpected non-DQI components')
    return [0, n, 4*x3, 4*x3, 4*x3, 4*x2, 4*x2, 4*x1, 4*b0, 4*bc]


def opcode_shapes(ops):
    arity = (ops & 48) >> 4
    target_bits = ((ops & 64) != 0) & ((ops & 127) != 6) & ((ops & 127) != 7)
    return np.array([len(ops), (arity == 3).sum(), (arity == 2).sum(), (arity == 1).sum(),
                     target_bits.sum(), ((ops & 128) != 0).sum(), 0, 0, 0], dtype=np.int64)


def scan_parent(path, member):
    """Record plane cut locations and inspect the exact control anchors."""
    with raw_tape(path, member) as source:
        reader = Reader(source)
        magic, ver, q, b, regs, *counts = HEADER.unpack(reader.read(HEADER.size))
        if (magic, ver, q, b, regs, counts[0]) != (MAGIC, 2, 889, BASE_BITS, 4165, 179554803):
            raise ValueError('wrong base header')
        for _ in range(regs):
            reader.transfer(reader.packet(0))
        sizes = geometries(counts)
        tail_at = counts[0] - OLD_TAIL
        cursor = 0
        prefix = np.zeros(9, dtype=np.int64)
        reader.packet(1, sizes[1])
        while cursor < ROUTE_PC:
            n = min(ROUTE_PC - cursor, CHUNK)
            prefix += opcode_shapes(np.frombuffer(reader.read(n), dtype=np.uint8))
            cursor += n
        if reader.read(1) != bytes([129]):
            raise ValueError('full-path routing anchor moved')
        reader.transfer(tail_at - ROUTE_PC - 1)
        tail = np.frombuffer(reader.read(OLD_TAIL), dtype=np.uint8)
        if (tail[0], tail[-(BASE_BITS-PARENT_CLEAR_START)-1]) != (129, 1):
            raise ValueError('short-path guard or terminator moved')
        if not np.all(tail[-(BASE_BITS-PARENT_CLEAR_START):] == 64):
            raise ValueError('private bit cleanup moved')
        drop = opcode_shapes(tail)
        drop_sizes = geometries(drop)
        prefix_sizes = geometries(prefix)
        # Remap the append-only kernel only after validating the base selector,
        # tail branch bit and ordered private cleanup.
        for kind in range(2, 10):
            reader.packet(kind, sizes[kind])
            if kind == 8:
                cleanup_bytes = 4*(BASE_BITS-PARENT_CLEAR_START)
                reader.transfer(sizes[kind] - cleanup_bytes)
                actual = np.frombuffer(reader.read(cleanup_bytes), dtype='<u4')
                if not np.array_equal(actual, np.arange(PARENT_CLEAR_START, BASE_BITS)):
                    raise ValueError('private cleanup targets differ')
            elif kind == 9:
                reader.transfer(prefix_sizes[kind])
                if struct.unpack('<I', reader.read(4))[0] != ORIGINAL_OTHER:
                    raise ValueError('routing anchor condition differs')
                rest = sizes[kind] - prefix_sizes[kind] - 4
                reader.transfer(rest - drop_sizes[kind])
                if struct.unpack('<I', reader.read(4))[0] != PROJECT:
                    raise ValueError('short-path guard condition differs')
                reader.transfer(drop_sizes[kind] - 4)
            else:
                reader.transfer(sizes[kind])
        reader.packet(10, 0)
        reader.packet(11, 8)
        if reader.read(8) != bytes(8) or reader.done() != BASE_SHA:
            raise ValueError('f8108a0e SHA-256 mismatch')
    return np.array(counts), prefix_sizes, drop, tail_at


def remap_kernel(path, *, private_base=BASE_BITS, register_sha=None):
    with path.open('rb') as raw:
        reader = Reader(raw)
        magic, version, q, b, regs, *counts = HEADER.unpack(reader.read(HEADER.size))
        if (magic, version, q, regs) != (MAGIC, 2, 889, 4165) or b <= MASK_SIZE:
            raise ValueError('invalid full-width rank completion kernel')
        interface = hashlib.sha256()
        for _ in range(regs):
            length = reader.packet(0)
            interface.update(PACKET.pack(0, length))
            reader.transfer(length, interface.update)
        if register_sha is not None and interface.hexdigest() != register_sha:
            raise ValueError('decoder register interface differs from its parent')
        final_bits = b + private_base - MASK_SIZE
        if private_base < MASK_SIZE or final_bits >= 1 << 32:
            raise ValueError('invalid decoder bit allocation')
        result = []
        for kind, length in enumerate(geometries(counts)[1:], 1):
            reader.packet(kind, length)
            data = reader.read(length)
            if register_sha is not None:
                if kind == 1:
                    opcodes = np.frombuffer(data, dtype=np.uint8)
                    if not np.array_equal(opcode_shapes(opcodes), counts):
                        raise ValueError('decoder opcode counts disagree with its header')
                    if not np.isin(opcodes & 127, [0, 1, 16, 17, 18, 32, 33, 34, 48, 49, 50, 64, 65, 66, 80]).all():
                        raise ValueError('unsupported decoder opcode')
                    pushes = opcodes == 129
                    pops = opcodes == 1
                    scope = pushes.astype(np.int8) - pops.astype(np.int8)
                    depth = np.cumsum(scope[scope != 0], dtype=np.int64)
                    if len(depth) and (depth.min() < 0 or depth[-1] != 0):
                        raise ValueError('decoder escapes the parent condition scope')
                elif 2 <= kind <= 7 and np.any(np.frombuffer(data, dtype='<u4') >= q):
                    raise ValueError('decoder addresses a qubit outside the parent width')
                elif kind == 8 and np.any(np.frombuffer(data, dtype='<u4') < MASK_SIZE):
                    raise ValueError('decoder writes an input mask bit')
            if kind in (8, 9):
                words = np.frombuffer(data, dtype='<u4').copy()
                if np.any(words >= b):
                    raise ValueError('unexpected bit operand in quantum kernel')
                words[words >= MASK_SIZE] += private_base - MASK_SIZE
                data = words.tobytes()
            result.append(data)
        if reader.packet(10, 0) or reader.packet(11, 8) != 8 or reader.read(8) != bytes(8):
            raise ValueError('unsupported kernel footer')
        reader.done()
        return result, np.array(counts), final_bits


def branch_fragment(gates):
    codes = []
    target, conditions = [], []
    for op, dest, condition in gates:
        codes.append(op)
        if op & 64:
            target.append(dest)
        if op & 128:
            conditions.append(condition)
    ops = bytes(codes)
    counts = opcode_shapes(np.frombuffer(ops, dtype=np.uint8))
    return [ops, b'', b'', b'', b'', b'', b'',
            np.array(target, dtype='<u4').tobytes(), np.array(conditions, dtype='<u4').tobytes()], counts


def router(enabled):
    if not enabled:
        return branch_fragment([])
    tmp = BASE_BITS
    gates = [(65,tmp,None)]
    gates.extend((192,tmp,condition) for condition in RESCUE_CONTROLS)
    gates += [(129,None,PROJECT), (129,None,tmp), (65,ORIGINAL_FULL,None), (64,PROJECT,None),
              (1,None,None), (1,None,None), (64,tmp,None)]
    return branch_fragment(gates)


def build(args):
    counts, prefix, omit, tail_at = scan_parent(args.parent, args.member)
    kernel, kernel_counts, final_bits = remap_kernel(args.kernel)
    before, before_count = router(args.rescue)
    push, push_count = branch_fragment([(129,None,PROJECT)])
    close, close_count = branch_fragment([(1,None,None)] + [(64,b,None) for b in range(PARENT_CLEAR_START,BASE_BITS)])
    counts_new = counts - omit + kernel_counts + before_count + push_count + close_count
    old_sizes, drop_sizes, new_sizes = map(geometries, (counts, omit, counts_new))
    out_hash = hashlib.sha256()
    temp = args.out.with_name(args.out.name + '.in-progress')
    try:
        with raw_tape(args.parent,args.member) as raw, temp.open('wb') as dest:
            compressor = zstd.ZstdCompressor(level=7, threads=3)
            with compressor.stream_writer(dest, closefd=False) as comp:
                def write(data):
                    out_hash.update(data)
                    comp.write(data)

                reader = Reader(raw)
                reader.read(HEADER.size)
                write(HEADER.pack(MAGIC,2,889,final_bits,4165,*counts_new))
                for _ in range(4165):
                    length = reader.packet(0)
                    write(PACKET.pack(0,length))
                    write(reader.read(length))
                for i in range(1,10):
                    reader.packet(i,old_sizes[i])
                    write(PACKET.pack(i,new_sizes[i]))
                    reader.transfer(prefix[i],write)
                    write(before[i-1])
                    reader.transfer(old_sizes[i] - prefix[i] - drop_sizes[i],write)
                    reader.transfer(drop_sizes[i])
                    write(push[i-1])
                    write(kernel[i-1])
                    write(close[i-1])
                for i in (10,11):
                    length = reader.packet(i)
                    write(PACKET.pack(i,length))
                    write(reader.read(length))
                if reader.done() != BASE_SHA:
                    raise ValueError('parent changed during generation')
        temp.replace(args.out)
    finally:
        temp.unlink(missing_ok=True)
    with args.out.open('rb') as archived:
        compressed_sha = hashlib.file_digest(archived, 'sha256').hexdigest()
    result = dict(parent_sha256=BASE_SHA, sha256=out_hash.hexdigest(),
                  compressed_sha256=compressed_sha,
                  qubits=889, classical_bits=final_bits, instructions=int(counts_new[0]),
                  old_short_paid=int(omit[1]), short_paid=int(kernel_counts[1]),
                  old_short_location=tail_at, route_location=ROUTE_PC, chart_positions=list(range(34)),
                  rescue_controls=list(RESCUE_CONTROLS) if args.rescue else [])
    args.receipt.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent',type=Path)
    parser.add_argument('kernel',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('receipt',type=Path)
    parser.add_argument('--member',default=BASE_MEMBER)
    parser.add_argument('--rescue',action='store_true')
    build(parser.parse_args())


if __name__ == '__main__':
    main()
