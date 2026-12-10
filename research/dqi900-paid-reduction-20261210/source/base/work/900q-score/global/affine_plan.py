"""Read a linear rewrite plan and independently check its action on the full basis."""

import struct

import numpy as np


IDENTITY = [1 << i for i in range(900)]
CONSTANT = 1 << 900


def affine_plan(path):
    with path.open('rb') as f:
        assert f.read(8) == b'DQIAFF01'
        while header := f.read(12):
            start, stop, length = struct.unpack('<III', header)
            data = f.read(4*length)
            assert len(data) == 4*length and length < stop-start
            yield start, stop, data


def affine_columns(data):
    w = np.frombuffer(data, dtype='<u4')
    op = w.astype(np.uint8)
    a, b = (w >> 8) & 1023, (w >> 18) & 1023
    flips = op == 0x11
    assert np.all(np.isin(op, (0x11,0x21,0x22)))
    d = dict.fromkeys(range(1,10), b'')
    d[1] = op.tobytes()
    d[5] = a[~flips].astype('<u4').tobytes()
    d[6] = b[~flips].astype('<u4').tobytes()
    d[7] = a[flips].astype('<u4').tobytes()
    return d


def action(columns):
    rows = IDENTITY.copy()
    assert not any(columns[tag] for tag in (2,3,4,8,9))
    a, b, x = [iter(memoryview(columns[tag]).cast('I')) for tag in (5,6,7)]
    for op in columns[1]:
        if op == 0x11:
            q = next(x)
            rows[q] ^= CONSTANT
        else:
            i, j = next(a), next(b)
            if op == 0x21:
                rows[j] ^= rows[i]
            elif op == 0x22:
                rows[i], rows[j] = rows[j], rows[i]
            else:
                raise ValueError('an affine block contains a guard or non-affine operation')
    assert all(next(operand, None) is None for operand in (a,b,x))
    return rows
