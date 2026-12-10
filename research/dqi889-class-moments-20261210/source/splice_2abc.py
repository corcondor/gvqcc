"""Replace only 2abc4bb8's guarded short circuit in the published KMB."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import struct
import tempfile

import numpy as np
import zstandard as zstd

from full_tape import CHUNK, HEADER, MAGIC, PACKET, PROJECT, Reader, geometries, opcode_shapes, raw_tape, remap_kernel


PARENT = '2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e'
EXPECTED = '81aef7bceff51190967e8f389ec5f42eadce8faa69788a323264230238acaa7f'
SHORT_PUSH = 177915679
SHORT_POP = 179492671


def scan(parent):
    with raw_tape(parent) as file:
        r = Reader(file)
        head = HEADER.unpack(r.read(HEADER.size))
        if head[:6] != (MAGIC,2,889,220480,4165,179493552):
            raise ValueError('unexpected 2abc4bb8 KMB header')
        registers = hashlib.sha256()
        for _ in range(head[4]):
            length = r.packet(0)
            registers.update(PACKET.pack(0, length))
            r.transfer(length, registers.update)
        shape = geometries(head[5:])
        r.packet(1, shape[1])

        def counts(ops):
            out = np.zeros(9, dtype=np.int64)
            while ops:
                count = min(ops, CHUNK)
                out += opcode_shapes(np.frombuffer(r.read(count), dtype=np.uint8))
                ops -= count
            return out

        before = counts(SHORT_PUSH)
        push = r.read(1)
        if push != bytes([129]):
            raise ValueError('short-arm opener moved')
        removed = counts(SHORT_POP-SHORT_PUSH-1)
        if r.read(1) != bytes([1]):
            raise ValueError('short-arm terminator moved')
        r.transfer(shape[1]-SHORT_POP-1)
        for plane in range(2,9):
            r.transfer(r.packet(plane,shape[plane]))
        r.packet(9,shape[9])
        guard = geometries(before)[9]
        r.transfer(guard)
        if struct.unpack('<I',r.read(4))[0] != PROJECT:
            raise ValueError('short-arm selector moved')
        r.transfer(shape[9]-guard-4)
        for plane in (10,11):
            r.transfer(r.packet(plane))
        if r.done() != PARENT or removed[1] != 8394:
            raise ValueError('parent SHA-256 or short-arm paid changed')
        return head, before + opcode_shapes(np.frombuffer(push,dtype=np.uint8)), removed, registers.hexdigest()


def audit(parent, result, head, counts, bits, cut, omit, kernel):
    """Compare every untouched operand and opcode with the pinned parent."""
    outside = hashlib.sha256()
    outside_bytes = 0
    with raw_tape(parent) as old_source, raw_tape(result) as new_source:
        old, new = Reader(old_source), Reader(new_source)
        if HEADER.unpack(old.read(HEADER.size)) != head:
            raise ValueError('parent header changed during decoder replacement')
        if HEADER.unpack(new.read(HEADER.size)) != (*head[:3], bits, head[4], *counts):
            raise ValueError('result header differs from the decoder splice')

        def same(n):
            nonlocal outside_bytes
            while n:
                chunk = old.read(min(n, CHUNK))
                if new.read(len(chunk)) != chunk:
                    raise ValueError('a byte outside the decoder body changed')
                outside.update(chunk)
                outside_bytes += len(chunk)
                n -= len(chunk)

        for _ in range(head[4]):
            n = old.packet(0)
            new.packet(0, n)
            same(n)
        old_sizes, new_sizes = map(geometries, (head[5:], counts))
        for plane in range(1, 10):
            old.packet(plane, old_sizes[plane])
            new.packet(plane, new_sizes[plane])
            same(cut[plane])
            old.transfer(omit[plane])
            decoder = memoryview(kernel[plane - 1])
            for offset in range(0, len(decoder), CHUNK):
                block = decoder[offset:offset+CHUNK]
                if new.read(len(block)) != block:
                    raise ValueError('inserted instructions differ from the decoder')
            same(old_sizes[plane]-cut[plane]-omit[plane])
        for plane in (10, 11):
            n = old.packet(plane)
            new.packet(plane, n)
            same(n)
        if old.done() != PARENT:
            raise ValueError('parent SHA-256 mismatch during audit')
        return new.done(), outside.hexdigest(), outside_bytes


def build(parent, short, destination, *, decoder_only=False, expected=EXPECTED):
    head, prefix, removed, registers = scan(parent)
    if decoder_only:
        kernel, added, bits = remap_kernel(short, private_base=head[3], register_sha=registers)
    else:
        kernel, added, bits = remap_kernel(short)
    counts = np.array(head[5:],dtype=np.int64) - removed + added
    old, cut, omit, final = map(geometries, (head[5:],prefix,removed,counts))
    if destination.exists():
        raise FileExistsError(destination)
    digest = hashlib.sha256()
    audit_result = {}
    with tempfile.NamedTemporaryFile(dir=destination.parent, suffix='.zst', delete=False) as staging:
        pending = Path(staging.name)
    try:
        with raw_tape(parent) as file, pending.open('wb') as disk, \
             zstd.ZstdCompressor(level=3,threads=2).stream_writer(disk,closefd=False) as archive:
            r = Reader(file)

            def write(data):
                digest.update(data)
                archive.write(data)

            r.read(HEADER.size)
            write(HEADER.pack(*head[:3], bits, head[4], *counts))
            for _ in range(head[4]):
                n = r.packet(0)
                write(PACKET.pack(0,n)); r.transfer(n,write)
            for plane in range(1,10):
                r.packet(plane,old[plane])
                write(PACKET.pack(plane,final[plane]))
                r.transfer(cut[plane],write)
                r.transfer(omit[plane])
                write(kernel[plane-1])
                r.transfer(old[plane]-cut[plane]-omit[plane],write)
            for plane in (10,11):
                n = r.packet(plane)
                write(PACKET.pack(plane,n)); r.transfer(n,write)
            if r.done() != PARENT or (expected is not None and digest.hexdigest() != expected):
                raise ValueError(f'parent or output SHA-256 mismatch ({digest.hexdigest()})')
        if decoder_only:
            checked, outside_sha, outside_bytes = audit(parent, pending, head, counts, bits, cut, omit, kernel)
            if checked != digest.hexdigest():
                raise ValueError('audited KMB SHA-256 differs from the written stream')
            audit_result = dict(guard=PROJECT, first_replaced_instruction=SHORT_PUSH+1,
                                first_retained_instruction_after_decoder=SHORT_POP,
                                outside_payload_sha256=outside_sha, outside_payload_bytes=outside_bytes)
        os.link(pending, destination)
    finally:
        pending.unlink(missing_ok=True)
    return dict(parent_sha256=PARENT, raw_sha256=digest.hexdigest(), qubits=889,
                classical_bits=int(bits), operations=int(counts[0]),
                prior_short_paid=int(removed[1]), resulting_short_paid=int(added[1]), **audit_result)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent', type=Path)
    p.add_argument('short', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--decoder-only', action='store_true',
                   help='check that the splice changes only the short decoder')
    p.add_argument('--expected-sha256')
    args = p.parse_args()
    expected = args.expected_sha256 or (None if args.decoder_only else EXPECTED)
    print(json.dumps(build(args.parent,args.short,args.out,
                           decoder_only=args.decoder_only,expected=expected)),flush=True)
