"""Read and write the small set of KickMix operations used by the pinned InvSqrt."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import hashlib
from pathlib import Path
import sys

import kickmix as km


OP_NAMES = ("X","Z","CX","CZ","CCX","CCZ","SWAP","CSWAP","NEG",
            "Z_POW","HMR","BIT_STORE0","BIT_STORE1","BIT_INVERT","PUSH_CONDITION","POP_CONDITION","R")


@dataclass(frozen=True)
class Gate:
    name: str
    qubits: tuple[int,...]
    condition: int | None
    bit: int | None
    angle: Fraction | None
    source: str


def parse(text):
    registers,gates = [],[]
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        name,*parts = line.split()
        if name in ("APPEND_TO_REGISTER","REGISTER"):
            registers.append(line)
            continue
        if name not in OP_NAMES:
            raise ValueError(f"Unsupported operation {line}")
        condition = None
        if "if" in parts:
            index = parts.index("if")
            [guard] = parts[index+1:]
            assert guard.startswith("b")
            condition = int(guard[1:])
            parts = parts[:index]
        q = tuple(int(s[1:]) for s in parts if s.startswith("q"))
        bits = [int(s[1:]) for s in parts if s.startswith("b")]
        angle = Fraction(parts[1]) if name=="Z_POW" else None
        gates.append(Gate(name,q,condition,bits[0] if bits else None,angle,line))
    return registers,gates


def load(path):
    c = km.Circuit.from_file(str(path),format="kmb")
    regs,gates = parse(str(c))
    assert len(gates)==len(c)
    return c,regs,gates


def units(angle):
    ratio = angle/2*(1<<64)
    return ((2*ratio.numerator+ratio.denominator)//(2*ratio.denominator))% (1<<64)


def save_ops(gates,path):
    with Path(path).open("w",encoding="ascii",newline="\n") as f:
        f.write(f"{len(gates)}\n")
        for g in gates:
            q = g.qubits+(-1,)*(3-len(g.qubits))
            c = -1 if g.condition is None else g.condition
            b = -1 if g.bit is None else g.bit
            phase = units(g.angle) if g.angle is not None else 0
            f.write(" ".join(str(v) for v in (OP_NAMES.index(g.name),*q,c,b,phase))+"\n")


def write_kmb(registers,lines,path):
    content = "\n".join((*registers,*lines))+"\n"
    c = km.Circuit(content)
    c.to_file(str(path),format="kmb")
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


if __name__=="__main__":
    save_ops(load(Path(sys.argv[1]))[2],sys.argv[2])
