"""Compare the actual Native measurement words, including guard-off HMR."""
import ctypes as ct
import hashlib
from pathlib import Path

import numpy as np


class Slice(ct.Structure):
    _fields_ = [("instructions", ct.c_size_t), ("columns", ct.c_void_p * 9), ("pure_classical", ct.c_size_t)]


def measure(path, samples=4096):
    engine = ct.CDLL(str(Path(path).resolve())).run_slices
    ptr, size = ct.c_void_p, ct.c_size_t
    engine.argtypes = [ptr, size, size, size, ct.c_bool, ptr, ptr, size, ptr, ptr, size, ptr, ptr, ptr, ptr, ptr, ptr]
    engine.restype = ct.c_int
    # Twice measure a known one. Disable every second measurement with a zero bit.
    # In the following round the surviving state flips before the active HMR.
    ops = np.tile(np.array([0x11, 0xd0, 0x11, 0x50], dtype=np.uint8), samples)
    q = np.zeros(len(ops), dtype="<u4")
    target = np.arange(2*samples, dtype="<u4")
    guard = np.full(samples, 2*samples, dtype="<u4")
    seed = np.arange(8, dtype="<u4")*137013
    q_ids = np.array([0], dtype="<u4")
    q_in = np.zeros(32, dtype=np.uint8)
    b_in = np.zeros(32*len(target), dtype=np.uint8)
    q_out, b_out, phase = np.empty_like(q_in), np.empty_like(b_in), np.empty_like(q_in)
    counters = np.zeros(256, dtype="<u8")
    raw = (ct.c_void_p * 9)(ops.ctypes.data, 0, 0, 0, 0, 0, q.ctypes.data, target.ctypes.data, guard.ctypes.data)
    cut = Slice(len(ops), raw, 0)
    address = lambda obj: obj.ctypes.data
    if engine(ct.byref(cut), 1, 1, len(target)+1, False, None, address(seed), 1, address(q_ids), address(q_in),
              len(target), address(target), address(b_in), address(q_out), address(b_out), address(phase),
              address(counters)):
        raise RuntimeError("Native measurement check failed")
    return b_out.tobytes()+phase.tobytes()+q_out.tobytes()


def check(reference, accelerated):
    original, fast = measure(reference), measure(accelerated)
    if original != fast:
        raise ValueError("the accelerated Native engine uses a different measurement RNG stream")
    return dict(bits=8*len(original), sha256=hashlib.sha256(original).hexdigest())
