"""Minimal KickMix circuit emitter for reversible X/CX/CCX and dyadic phases."""

from __future__ import annotations

from fractions import Fraction
import hashlib
from pathlib import Path

import kickmix as km


class Circuit:
    def __init__(self):
        self.registers = {}
        self.width = 0
        self.gates = []

    def wires(self, count, name=None):
        wires = tuple(range(self.width, self.width + count))
        self.width += count
        if name is not None:
            if name in self.registers:
                raise ValueError(f"Duplicate register {name}")
            self.registers[name] = wires
        return wires

    def gate(self, kind, *wires):
        self.gates.append((kind, *wires))

    def toggle(self, controls, target):
        self.gate(("X", "CX", "CCX")[len(controls)], *controls, target)

    def phase(self, wire, turns):
        turns = Fraction(turns) % 1
        if turns:
            self.gates.append(("Z_POW", wire, 2 * turns))

    def save(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        kmx = path.with_suffix(".kmx")
        with kmx.open("w", encoding="ascii", newline="\n") as stream:
            for index, (name, wires) in enumerate(self.registers.items()):
                for wire in wires:
                    stream.write(f"APPEND_TO_REGISTER q{wire} r{index}\n")
                stream.write(f'REGISTER r{index} "{name}"\n')
            for kind, *args in self.gates:
                if kind == "Z_POW":
                    q, fraction = args
                    # KMX takes a decimal. A dyadic's decimal expansion can
                    # be written exactly using its denominator's bit length.
                    n, d = fraction.as_integer_ratio()
                    digits = d.bit_length() - 1
                    assert d == 1 << digits
                    mantissa = n * 5**digits
                    value = str(mantissa).zfill(digits+1)
                    literal = value + ".0" if not digits else value[:-digits] + "." + value[-digits:]
                    stream.write(f"Z_POW q{q} {literal}\n")
                else:
                    stream.write(kind + "".join(f" q{q}" for q in args) + "\n")
        circuit = km.Circuit.from_file(str(kmx), format="kmx")
        if circuit.num_qubits != self.width or len(circuit) != len(self.gates):
            raise AssertionError("Serialization changed circuit dimensions")
        circuit.to_file(str(path), format="kmb")
        kmx.unlink()
        return resources(circuit, path)


def resources(circuit, path):
    stats = circuit.operation_statistics()
    with Path(path).open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return dict(sha256=digest, qubits=circuit.num_qubits, instructions=len(circuit),
                toffoli_like=int(stats.num_toffoli_like), t_like=int(stats.num_t_like),
                non_clifford_rotations=int(stats.num_z_pow(min_clifford_hierarchy_level=4)))
