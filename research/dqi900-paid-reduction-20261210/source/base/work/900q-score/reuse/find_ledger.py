"""Locate the four published temporal-product substitutions in the scored DQI."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

import numpy as np


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scan_accepted import PIN


# Gate operands and offsets from PR #660's raw-source port of the #659 ledger.
SITES = (
    (138738056, (50, 145, 23), 138914875, (50, 64, 406)),
    (139316914, (283, 262, 427), 139436790, (262, 397, 326)),
    (139836553, (490, 448, 832), 139989129, (467, 521, 68)),
    (140416775, (682, 647, 632), 140445984, (682, 577, 530)),
)


def gate_columns(path):
    digest = hashlib.sha256()
    with ZipFile(path) as archive, archive.open('dqi.kmb') as raw:
        def take(count):
            data = raw.read(count)
            if len(data) != count:
                raise ValueError('truncated KMB')
            digest.update(data)
            return data

        header = struct.unpack('<16s4I9Q', take(104))
        assert header[1:6] == (2, 900, 693816, 4165, 159390997)
        for _ in range(header[4]):
            tag, count = struct.unpack('<QQ', take(16))
            assert tag == 0
            take(count)
        tag, count = struct.unpack('<QQ', take(16))
        assert (tag, count) == (1, header[5])
        codes = take(count)
        is_three_qubit = np.zeros(256, dtype=np.bool_)
        is_three_qubit[[48, 49, 50, 176, 177, 178]] = True
        positions = np.flatnonzero(is_three_qubit[np.frombuffer(codes, np.uint8)])
        opcode = np.frombuffer(codes, np.uint8)[positions]
        del codes
        cols = []
        for column in (2, 3, 4):
            kind, size = struct.unpack('<QQ', take(16))
            assert (kind, size) == (column, 4 * len(positions))
            cols.append(np.frombuffer(take(size), dtype='<u4'))
        while data := raw.read(8 << 20):
            digest.update(data)
    assert digest.hexdigest() == PIN
    return positions, opcode, cols


def match(archive):
    positions, opcodes, columns = gate_columns(archive)

    def matches(wires):
        a, b, t = columns
        x, y, z = wires
        # The two Toffoli controls are interchangeable.
        chosen = (opcodes == 49) & (t == z) & (((a == x) & (b == y)) | ((a == y) & (b == x)))
        return positions[chosen].tolist()

    rows = []
    for left, initial, right, terminal in SITES:
        first, last = matches(initial), matches(terminal)
        # The source stages have stable order and only local inserted/deleted gates.
        nearby = [(a, b) for a, b in itertools.product(first, last)
                  if abs(a - left) < 1_000_000 and abs((b - a) - (right - left)) <= 20_000]
        rows.append(dict(source_start=left, source_end=right, initial=initial, terminal=terminal,
                         starts=first, ends=last, nearby_pairs=nearby))
    return dict(parent_sha256=PIN, source_submission=59633099, sites=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('receipt', type=Path)
    args = parser.parse_args()
    output = json.dumps(match(args.archive), indent=2)
    args.receipt.write_text(output + '\n', encoding='utf-8')
    print(output)
