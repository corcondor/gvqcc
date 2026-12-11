"""Complete inverse square root oracles in two different representations."""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path

from circuit import Circuit


WIDTH = 22
MAX_X = 3 * (2**10 - 2)**2
PRECISION = 36
ANGLE_PRECISION = 52
PREFIX_BITS = 7


def majority(a, b, c, output):
    present = tuple(x for x in (a, b, c) if x is not None)
    if len(present) < 2:
        return ()
    if len(present) == 2:
        return (("CCX", *present, output),)
    # ab XOR (a XOR b)c.
    return (("CCX", a, b, output), ("CX", a, b),
            ("CCX", b, c, output), ("CX", a, b))


@lru_cache(maxsize=4096)
def adder(source, dest, carries, guard):
    """Modulo addition, including a controlled sum with clean carries."""
    n = len(dest)
    x = source[:n] + (None,) * max(0, n-len(source))
    c = (None, *carries[:n-1])
    gates = []
    prep = [majority(x[i], dest[i], c[i], c[i+1]) for i in range(n-1)]
    for operations in prep:
        gates.extend(operations)
    for i in range(n-1, -1, -1):
        if i < n-1:
            gates.extend(reversed(prep[i]))
        for source_wire in (x[i], c[i]):
            if source_wire is not None:
                gates.append(("CX", source_wire, dest[i]) if guard is None
                             else ("CCX", guard, source_wire, dest[i]))
    return tuple(gates)


def build_radix8():
    circuit = Circuit()
    x = circuit.wires(WIDTH, "x")
    # Three digit bits per level, including the possible integer bit at x=1.
    y_width = 3 * ((PRECISION+3)//3)
    y = circuit.wires(y_width)
    xy = circuit.wires(WIDTH+y_width)
    remainder = circuit.wires(WIDTH+2*y_width+2)
    carries = circuit.wires(len(remainder)-1)
    circuit.gate("X", remainder[2*PRECISION])
    boolean = list(circuit.gates)

    def update(gates):
        gates = tuple(gates)
        boolean.extend(gates)
        circuit.gates.extend(gates)

    def add(source, dest, shift, guard=None):
        if shift >= len(dest):
            return ()
        return adder(source, dest[shift:], carries, guard)

    for slot in reversed(range(0, y_width, 3)):
        # A true threshold contributes binary(b) XOR binary(b-1) to the digit.
        # The seven predicates use one common r and x*y for this radix step.
        for trial in range(1, 8):
            subtract = []
            for factor, src, start in ((trial, xy, slot+1), (trial**2, x, 2*slot)):
                for offset in range(factor.bit_length()):
                    if (factor >> offset) & 1:
                        subtract.extend(reversed(add(src, remainder, start+offset)))
            update(subtract)
            sign = remainder[-1]
            toggles = trial ^ (trial-1)
            update([("X", sign), *(("CX", sign, y[slot+i]) for i in range(3)
                                    if (toggles >> i) & 1), ("X", sign)])
            update(reversed(subtract))

        for j in range(slot+2, slot-1, -1):
            bit = y[j]
            commit = [
                *reversed(add(xy, remainder, j+1, bit)),
                *reversed(add(x, remainder, 2*j, bit)),
                *add(x, xy, j, bit),
            ]
            update(commit)
            circuit.phase(bit, Fraction(1 << j, 1 << PRECISION))
    circuit.gates.extend(reversed(boolean))
    return circuit, {"fractional_bits": PRECISION, "radix": 8, "digits": y_width//3,
                     "remainder_qubits": len(remainder), "xy_qubits": len(xy)}


def dyadic_turns(value):
    return Fraction(round(math.ldexp(value, ANGLE_PRECISION)), 1 << ANGLE_PRECISION)


def tensor_coefficients(low, high):
    center = (low+high-1) / 2
    unit = center**-0.5
    delta = (low-center) / center
    return (unit * (1 - 0.5*delta + 0.375*delta**2),
            unit / center * (-0.5 + 0.75*delta),
            unit * 0.375 / center**2)


def build_tensor_train():
    """Dyadic prefix selects a Taylor row, with rank-3 suffix translation cores."""
    circuit = Circuit()
    x = circuit.wires(WIDTH, "x")
    prefix = circuit.wires(WIDTH+1)
    outer, inner = circuit.wires(2)
    leaves = []
    circuit.gate("X", prefix[0])

    def leaf(low, high, bits, flag):
        coeff = tensor_coefficients(low, high)
        circuit.phase(flag, dyadic_turns(coeff[0]))
        for i in range(bits):
            w = 1 << i
            circuit.gate("CCX", flag, x[i], outer)
            circuit.phase(outer, dyadic_turns(coeff[1]*w + coeff[2]*w*w))
            for j in range(i):
                circuit.gate("CCX", outer, x[j], inner)
                circuit.phase(inner, dyadic_turns(2*coeff[2]*w*(1 << j)))
                circuit.gate("CCX", outer, x[j], inner)
            circuit.gate("CCX", flag, x[i], outer)
        leaves.append((low, high, bits))

    def walk(lo, bits, depth):
        hi = lo + (1 << bits)
        if lo > MAX_X or hi <= 1:
            return
        fixed_mantissa = lo and lo.bit_length()-1-bits >= PREFIX_BITS
        if not bits or fixed_mantissa:
            leaf(lo, hi, bits, prefix[depth])
            return
        wire = x[bits-1]
        for value in (0, 1):
            # Each recursive call restores its children, so one flag per level
            # serves both branches. The input bits themselves are unchanged
            # at each leaf except for temporary polarity on higher bits.
            child = lo + (value << (bits-1))
            if child > MAX_X or child+(1 << (bits-1)) <= 1:
                continue
            if not value:
                circuit.gate("X", wire)
            circuit.gate("CCX", prefix[depth], wire, prefix[depth+1])
            if not value:
                circuit.gate("X", wire)
            walk(child, bits-1, depth+1)
            if not value:
                circuit.gate("X", wire)
            circuit.gate("CCX", prefix[depth], wire, prefix[depth+1])
            if not value:
                circuit.gate("X", wire)

    walk(0, WIDTH, 0)
    circuit.gate("X", prefix[0])
    return circuit, {"prefix_bits": PREFIX_BITS, "suffix_bond_rank": 3,
                     "angle_grid_turns_power": ANGLE_PRECISION, "leaves": leaves}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=["radix8", "tensor-train"])
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    if args.method == "radix8":
        circuit, evidence = build_radix8()
    else:
        circuit, evidence = build_tensor_train()
    result = dict(circuit.save(args.path), method=args.method, **evidence)
    args.path.with_suffix(".build.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({key:value for key,value in result.items() if key != "leaves"}), flush=True)


if __name__ == "__main__":
    main()
