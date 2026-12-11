"""Independent Boolean/phase replay of the serialized fused circuit.

The only Kickmix use is decoding the binary. Each bit in the packed arrays
stands for one input. HMR removes f and adds the sign (-1)^(m f). The next
block consists of one or more CZs conditioned on that same fresh coin.
Check f equals their combined phase parity before clearing the wire. No m is used elsewhere, so
the cancellation follows for both outcomes inductively at every erasure.
"""

import argparse
import json
from collections import deque
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path

import kickmix as km
import numpy as np

N = 3_133_452
MASK = (1 << 64) - 1


def replay(path):
    if not __debug__:
        raise RuntimeError("audit requires Python assertions")
    circuit = km.Circuit.from_file(str(path))
    assert circuit.num_qubits == 34

    tape = deque(str(circuit).splitlines())
    for j in range(22):
        assert tape.popleft() == f"APPEND_TO_REGISTER q{j} r0"
    assert tape.popleft() == 'REGISTER r0 "x"'
    x = np.arange(1, N + 1, dtype=np.uint32)

    def packed(b):
        return np.packbits(b, bitorder="little")

    words = [packed((x >> j) & 1) for j in range(22)]
    q = [b.copy() for b in words] + [
        np.zeros_like(words[0]) for _ in range(circuit.num_qubits - 22)
    ]
    valid = packed(x > 0)
    erasures = rotations = ops = 0
    # Accumulate exactly in Z/(2^64) by signed bit planes. Early exit when
    # carry/borrow vanishes. This is just the classical independent checker.
    phi = [np.zeros_like(valid) for _ in range(64)]

    def add(mask, weight):
        while weight:
            unit = abs(weight) & -abs(weight)
            k = unit.bit_length() - 1
            carry = mask.copy()
            while k < 64 and carry.any():
                prev = phi[k]
                phi[k] = prev ^ carry
                carry &= prev if weight > 0 else ~prev
                k += 1
            weight += -unit if weight > 0 else unit

    def wire(token):
        assert token.startswith("q") and 0 <= int(token[1:]) < circuit.num_qubits
        return int(token[1:])

    checks = 0
    while tape:
        line = tape.popleft()
        gate, *args = line.split()
        ops += 1
        if gate == "HMR":
            a = wire(args[0])
            assert args[1:] == [f"b{erasures}"]
            phase = np.zeros_like(valid)
            assert tape[0].startswith("CZ ")
            while tape and tape[0].startswith("CZ "):
                z = tape.popleft().split()
                ops += 1
                checks += 1
                assert z[3:] == ["if", args[1]]
                b, c = map(wire, z[1:3])
                assert len({a, b, c}) == 3
                phase ^= q[b] & q[c]
            assert np.array_equal(q[a], phase), (ops, line)
            q[a].fill(0)
            erasures += 1
        elif gate == "Z_POW":
            wt = Fraction(args[1]) * (1 << 63)
            assert wt.denominator == 1 and len(args) == 2
            add(q[wire(args[0])], int(wt))
            rotations += 1
        elif gate == "X":
            q[wire(args[0])] ^= valid
        elif gate == "CX":
            a, b = map(wire, args)
            q[b] ^= q[a]
        elif gate == "CCX":
            a, b, c = map(wire, args)
            q[c] ^= q[a] & q[b]
        elif gate == "CSWAP":
            a, b, c = map(wire, args)
            t = q[a] & (q[b] ^ q[c])
            q[b] ^= t
            q[c] ^= t
        else:
            raise ValueError(line)
    assert ops == len(circuit)  # register declarations are metadata
    assert all(np.array_equal(w, q[j]) for j, w in enumerate(words))
    assert not any(a.any() for a in q[22:])
    total = np.zeros(N, dtype=np.uint64)
    for k, plane in enumerate(phi):
        if plane.any():
            total |= (
                np.unpackbits(plane, bitorder="little", count=N).astype(np.uint64) << k
            )
    return total, erasures, checks, rotations


def verify(path):
    total, erasures, checks, rotations = replay(path)
    margin = 1 << 64
    worst = (0, 1, 0)
    for i, val in enumerate(total.tolist(), 1):
        r = isqrt((1 << 130) // i)
        delta = (val - ((r + 1) // 2)) & MASK
        error, tol = min(delta, (1 << 64) - delta), r >> 25
        assert error < tol, (i, error, tol)
        margin = min(margin, tol - error)
        if error * worst[1] > tol * worst[0]:
            worst = (error, tol, i)
    return {
        "sha256": sha256(path.read_bytes()).hexdigest(),
        "inputs": N,
        "phase_sha256": sha256(total.astype("<u8").tobytes()).hexdigest(),
        "fresh_hmr_blocks": erasures,
        "correction_czs": checks,
        "pointwise_and_checks": checks * N,
        "z_pow": rotations,
        "restored_inputs": N,
        "zero_scratch": N,
        "worst_x": worst[2],
        "worst_error_over_tolerance": worst[0] / worst[1],
        "min_margin_units_2m64": margin,
        "min_margin_turns": margin / 2**64,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("circuit", type=Path)
    print(json.dumps(verify(ap.parse_args().circuit), indent=2))
