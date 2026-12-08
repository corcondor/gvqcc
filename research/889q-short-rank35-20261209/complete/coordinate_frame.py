"""Build the involution reversing the 70 syndrome words and corresponding public-mask coordinates."""
from array import array
import sys

ORDER = 4095

def multiply(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 4096:
            a ^= 0x1053
    return result

def frame_planes():
    if sys.byteorder != 'little':
        raise ValueError('KMB operand arrays require little-endian words')
    ops, left, right, dst, src = bytearray(), array('I'), array('I'), array('I'), array('I')
    def classical_xor(control, target):
        ops.append(194)
        dst.append(target)
        src.append(control)
    for j in range(35):
        for k in range(12):
            ops.append(34)
            left.append(12*j + k)
            right.append(12*(69-j) + k)
    for j in range(1, 2048):
        for k in range(12):
            a, b = 12*j + k, 12*(ORDER-j) + k
            classical_xor(a, b)
            classical_xor(b, a)
            classical_xor(a, b)
    alpha71 = 1
    for _ in range(71):
        alpha71 = multiply(alpha71, 2)
    c = 1
    for j in range(1, ORDER):
        c = multiply(c, alpha71)
        rows = [multiply(1 << k, c) for k in range(12)]
        additions = []
        def add(source, destination):
            rows[destination] ^= rows[source]
            additions.append((source, destination))
        for k in range(12):
            if not (rows[k] >> k) & 1:
                other = next(i for i in range(k+1,12) if (rows[i] >> k) & 1)
                add(other, k)
            for i in range(12):
                if i != k and ((rows[i] >> k) & 1):
                    add(k, i)
        if rows != [1 << k for k in range(12)]:
            raise ValueError('noninvertible public-mask basis change')
        for s, d in reversed(additions):
            classical_xor(j*12+s, j*12+d)
    return {1:bytes(ops),5:left.tobytes(),6:right.tobytes(),8:dst.tobytes(),9:src.tobytes()}
