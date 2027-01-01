"""Rank and shared-rectangle planner for 1219 x 35 binary tables."""
import numpy as np


def bits(a):
    while a:
        yield (a & -a).bit_length()-1
        a &= a-1


def pack(v):
    return int.from_bytes(np.packbits(v, bitorder='little').tobytes(), 'little')


def planes(w, k):
    v = w[:, 5*k:5*k+5].astype(int)
    if k:
        v ^= w[:, 5*k-5:5*k]
    arr = ((v[:, :, None] >> np.arange(7)) & 1).reshape(1219, 35)
    left = arr[::16].copy()
    low = arr[:16] ^ arr[0]
    m = np.zeros((77, 16, 35), dtype=int)
    m.reshape(-1, 35)[:1219] = arr ^ left[np.arange(1219)//16] ^ low[np.arange(1219)%16]
    return [[pack(v) for v in x.T] for x in m[1:, 1:].transpose(1, 0, 2)], left, low


def add(basis, v, t=0):
    while v:
        i = v.bit_length()-1
        if i not in basis:
            basis[i] = (v, t)
            return None
        a, b = basis[i]
        v ^= a
        t ^= b
    return t
