"""Read 2abc4bb8's actual classical dispatch on the scored Native inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import struct
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'full889'))
from full_tape import (CHUNK, HEADER, MAGIC, ORIGINAL_FULL, ORIGINAL_OTHER, PACKET, PROJECT,
                       Reader, geometries, opcode_shapes)
from measure import LANES, bits_low_memory, digest_array, ordinary, read_lines, unpack_hex, km
from score_native256 import Runtime, TapeShape
EXPECTED = '2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e'
DISPATCH = 53147388
SELECTORS = (PROJECT, ORIGINAL_FULL, ORIGINAL_OTHER)


def locate(parent):
    with parent.open('rb') as source:
        reader = Reader(source)
        header = HEADER.unpack(reader.read(HEADER.size))
        if header[:6] != (MAGIC,2,889,220480,4165,179493552):
            raise ValueError('unexpected 2abc4bb8 dimensions')
        for _ in range(header[4]):
            reader.transfer(reader.packet(0))
        full = geometries(header[5:])
        reader.packet(1,full[1])
        prefix = np.zeros(9,dtype=np.int64)
        remaining = DISPATCH
        while remaining:
            payload = reader.read(min(remaining,CHUNK))
            prefix += opcode_shapes(np.frombuffer(payload,dtype=np.uint8))
            remaining -= len(payload)
        if reader.read(1) != bytes([129]):
            raise ValueError('dispatch instruction moved')
        reader.transfer(full[1]-DISPATCH-1)
        for kind in range(2,9):
            reader.transfer(reader.packet(kind,full[kind]))
        cut = geometries(prefix)
        reader.packet(9,full[9])
        reader.transfer(cut[9])
        if struct.unpack('<I',reader.read(4))[0] != ORIGINAL_OTHER:
            raise ValueError('dispatch condition moved')
        reader.transfer(full[9]-cut[9]-4)
        reader.packet(10,0)
        reader.packet(11,8)
        if reader.read(8) != bytes(8) or reader.done() != EXPECTED:
            raise ValueError('2abc4bb8 SHA-256 mismatch')
    return header,cut


def extract(parent, path):
    header, lengths = locate(parent)
    n = np.array(lengths)
    counts = [n[1], n[2]//4, n[5]//4, n[7]//4, n[8]//4, n[9]//4, 0, 0, 0]
    if any(counts[1:4]):
        raise ValueError('dispatch changed the quantum state')
    full = geometries(header[5:])
    with parent.open('rb') as source, path.open('wb') as out:
        reader = Reader(source)
        reader.read(HEADER.size)
        out.write(HEADER.pack(*header[:5], *counts))
        for _ in range(header[4]):
            size = reader.packet(0)
            out.write(PACKET.pack(0, size))
            out.write(reader.read(size))
        for i in range(1, 10):
            reader.packet(i, full[i])
            out.write(PACKET.pack(i, lengths[i]))
            reader.transfer(lengths[i], out.write)
            reader.transfer(full[i]-lengths[i])
        out.write(PACKET.pack(10, 0) + PACKET.pack(11, 8) + bytes(8))
        reader.packet(10, 0)
        reader.packet(11, 8)
        if reader.read(8) != bytes(8) or reader.done() != EXPECTED:
            raise ValueError('2abc4bb8 SHA-256 mismatch')


def audit(runtime, circuit, row):
    sy, masks, truth = ordinary(int(row['sample_seed']))
    if 'input_sha256' in row and digest_array(sy.astype('<u2'), masks.astype('<u2'), truth) != row['input_sha256']:
        raise ValueError('baseline input mismatch')
    s = km.array([km.q(i) for i in range(840)])
    m = km.array([km.b(i) for i in range(49140)] + [km.b(i) for i in SELECTORS])
    sim = runtime.Simulator(batch_size=LANES, debug_print=False, counting_operations=True,
                            seed=int(row['measurement_seed']))
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(s, bits_low_memory(sy, 12))
    sim.write_across_shots(m, np.pad(bits_low_memory(masks, 12), ((0,len(SELECTORS)), (0,0))))
    sim.do(circuit)
    flags = np.unpackbits(sim.b[-len(SELECTORS):], axis=1, bitorder='little').astype(bool)
    if not (flags.sum(axis=0) == 1).all():
        raise ValueError('dispatch flags are not mutually exclusive')
    short, full, other = flags
    outside = int((unpack_hex(row['error_bits']) & ~short).sum()) if 'error_bits' in row else 0
    return int(short.sum()), int(full.sum()), int(other.sum()), outside


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('raw_2abc', type=Path)
    p.add_argument('prefix', type=Path)
    p.add_argument('scored', type=Path)
    p.add_argument('receipt', type=Path)
    p.add_argument('--workers', type=int, default=8)
    args = p.parse_args()
    extract(args.raw_2abc, args.prefix)
    circuit = TapeShape(args.prefix)
    with args.prefix.open('rb') as prefix:
        sha = hashlib.file_digest(prefix, 'sha256').hexdigest()
    dll = Path(__file__).resolve().parents[1] / 'full889/score_native256.dll'
    results = {}
    with Runtime(dll, args.prefix, circuit, sha) as runtime, ThreadPoolExecutor(args.workers) as pool:
        for panel in ('paired','default','notebook'):
            rows = read_lines(args.scored/(panel+'.jsonl'))
            values = np.zeros(4,dtype=np.int64)
            for j, value in enumerate(pool.map(lambda row: audit(runtime,circuit,row),rows),1):
                values += value
                if j % 50 == 0 or j == len(rows):
                    print(panel,j,'/',len(rows),list(values),flush=True)
            short, full, other, outside = map(int,values)
            total = len(rows)*LANES
            gates = sum(row['paid'] for row in rows)
            available_paid = 285000*total - (gates - 8394*short)
            results[panel] = dict(shots=total, short=short, exact=full, other=other,
                                  known_failures_outside_short=outside if panel == 'paired' else None,
                                  baseline_phase=sum(row['phase'] for row in rows), baseline_paid=gates/total,
                                  short_replacement_max_mean_if_other_arms_unchanged=available_paid/short)
            args.receipt.write_text(json.dumps({'baseline':EXPECTED,'prefix_sha256':sha,'panels':results},
                                               indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
