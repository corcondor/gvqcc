"""Independent packed-array audit of ANGLE loaders with forty free targets.

This checker does not import the compiler, its symbolic executor, or its KMB
decoder. Address functions are 1,220-bit NumPy arrays. Target dependence is a
separate forty-column linear map. Every private X-measurement has its own
phase coefficient, regardless of reuse of the classical register.
"""
from pathlib import Path
import argparse
import hashlib
import json
import struct
import time

import numpy as np

N = 1219
LANES = (N + 63) // 64
FULL = np.full(LANES, np.uint64(0xffffffffffffffff))
FULL[-1] = np.uint64((1 << (N % 64)) - 1)


def packed(values):
    padded = np.zeros(LANES * 64, dtype=np.uint8)
    padded[:N] = np.asarray(values, dtype=np.uint8)
    return np.packbits(padded, bitorder='little').view('<u8')


def native_operations(path):
    raw = path.read_bytes()
    header = struct.unpack_from('<4I9Q', raw, 16)
    columns = {}
    cursor = 104
    while cursor < len(raw):
        key, length = struct.unpack_from('<QQ', raw, cursor)
        cursor += 16
        if 1 <= key <= 9:
            assert key not in columns
            columns[key] = raw[cursor:cursor + length]
        cursor += length
    assert cursor == len(raw)
    integers = {k: np.frombuffer(v, dtype='<u4') for k, v in columns.items() if k != 1}
    offsets = {k: 0 for k in integers}

    def take(k):
        offset = offsets[k]
        offsets[k] += 1
        return int(integers[k][offset])

    instructions = []
    for op in columns[1]:
        arity = (op >> 4) & 3
        wire_columns = ((), (7,), (5, 6), (2, 3, 4))[arity]
        wires = tuple(take(k) for k in wire_columns)
        measurement = take(8) if op & 64 else None
        condition = take(9) if op & 128 else None
        instructions.append((op, wires, measurement, condition))
    assert len(instructions) == header[4]
    assert all(offsets[k] == len(integers[k]) for k in integers)
    return header, instructions


def audit_one(path, words, k):
    header, instructions = native_operations(path)
    assert header[1] <= 128
    q = np.zeros((header[1], LANES), dtype='<u8')
    addresses = np.arange(N, dtype=np.uint16)
    for b in range(11):
        q[b] = packed((addresses >> b) & 1)
    target_tags = [0] * header[1]
    for b in range(35):
        target_tags[11 + b] = 1 << b
    initial_values = q.copy()
    initial_tags = list(target_tags)
    phases = {-1: np.zeros(LANES, dtype='<u8')}
    classical = {}
    coins = 0
    ccx = 0
    for index, (raw, wires, measurement, condition) in enumerate(instructions):
        op = raw & 127
        if op in (0, 16, 32, 48):
            value = FULL.copy()
            for w in wires:
                assert target_tags[w] == 0, ('phase depends on a target', k, index)
                value &= q[w]
            if condition is None:
                phases[-1] ^= value
            else:
                symbol = classical[condition & 0x7fffffff]
                phases[symbol] ^= value
                if condition >> 31:
                    phases[-1] ^= value
            continue
        assert condition is None, ('unsupported conditional value operation', k, index)
        if op == 17:
            q[wires[0]] ^= FULL
        elif op == 18:
            assert target_tags[wires[0]] == 0 and not np.any(q[wires[0]])
        elif op == 33:
            a, b = wires
            q[b] ^= q[a]
            target_tags[b] ^= target_tags[a]
        elif op == 34:
            left, right = wires
            q[[left, right]] = q[[right, left]]
            target_tags[left], target_tags[right] = target_tags[right], target_tags[left]
        elif op == 49:
            a, b, c = wires
            assert not (target_tags[a] or target_tags[b]), ('nonlinear target dependence', k, index)
            q[c] ^= q[a] & q[b]
            ccx += 1
        elif op == 80:
            w = wires[0]
            assert target_tags[w] == 0, ('measurement of a target', k, index)
            phases[coins] = q[w].copy()
            classical[measurement] = coins
            coins += 1
            q[w].fill(0)
        else:
            raise AssertionError(('unsupported opcode', k, index, raw))
    assert np.array_equal(q[:11], initial_values[:11]) and not np.any(q[46:]), ('invalid address or workspace',k)
    bits=np.unpackbits(q[11:46].view('u1'),axis=1,bitorder='little')[:,:N]
    delta=(bits.T.reshape(N,5,7)*(1<<np.arange(7))).sum(axis=2)
    assert target_tags == initial_tags, ('wrong arbitrary-target linear map', k)
    assert all(not np.any(v) for v in phases.values()), ('uncancelled phase', k)
    return dict(delta=delta,k=k, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                status='PASS_EXACT_PACKED_ARRAY_AND_TARGET_LINEAR_MAP',
                valid_addresses=N, arbitrary_target_bits=35,
                independent_measurement_symbols=coins, Toffoli=ccx,
                qubits=header[1], instructions=len(instructions))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('folder', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic()
    words = np.load(args.folder / 'submission.npz', allow_pickle=False)['angle_words']
    assert words.shape == (N, 75)
    records = [audit_one(args.folder / f'angle_k_{k}.kmb', words, k) for k in range(15)]
    result = dict(status='PASS_ALL_15_ARBITRARY_TARGET_XOR_CONTRACTS',
                  proof_method='Independent native decoder; packed address truth arrays; thirty-five free target coordinates; symbolic coefficients of every HMR outcome.',
                  scope='All 1219 valid addresses, all 2^35 target assignments, all private measurement outcomes. Symbolic coverage is not a shot count.',
                  total_loader_Toffoli_per_pass=sum(x['Toffoli'] for x in records),
                  records=records, seconds=time.monotonic()-start)
    args.out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'records'}))


if __name__ == '__main__':
    main()
