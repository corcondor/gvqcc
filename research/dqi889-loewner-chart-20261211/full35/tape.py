"""Column writer for the X/CX/SWAP/CCX subset of KMB v2."""
from array import array
from hashlib import file_digest
from struct import Struct, pack
import sys


MAGIC = bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
HEADER = Struct("<16s4I9Q")
OPCODES = {"X": 0x11, "CX": 0x21, "SWAP": 0x22, "CCX": 0x31}


def decode(lines):
    ops = []
    for line in lines:
        op, *args = line.split()
        ops.append((OPCODES[op], *(int(wire[1:]) for wire in args)))
    return ops


class Tape:
    def __init__(self, width):
        self.width = width
        self.ops = bytearray()
        self.groups = ((), (array("I"),), (array("I"), array("I")),
                       (array("I"), array("I"), array("I")))
        assert sys.byteorder == "little" and self.groups[1][0].itemsize == 4

    def extend(self, ops, mapper=None):
        groups, append_op = self.groups, self.ops.append
        if mapper is None:
            for op, *q in ops:
                append_op(op)
                for col, wire in zip(groups[op >> 4], q, strict=True):
                    col.append(wire)
        else:
            for op, *q in ops:
                append_op(op)
                for col, wire in zip(groups[op >> 4], q, strict=True):
                    col.append(mapper[wire])

    def from_lines(self, lines):
        self.extend(decode(lines))

    def mark(self):
        return len(self.ops), [len(group[0]) for group in self.groups[1:]]

    def truncate(self, mark):
        offset, lengths = mark
        del self.ops[offset:]
        for group, length in zip(self.groups[1:], lengths, strict=True):
            for column in group:
                del column[length:]

    def write(self, path, reverse=False):
        n1, n2, n3 = (len(self.groups[i][0]) for i in range(1, 4))
        name = b"data"
        register = pack("<II", len(name), self.width) + name
        register += array("I", (0x80000000 | q for q in range(self.width))).tobytes()
        with path.open("wb") as dest:
            dest.write(HEADER.pack(MAGIC, 2, self.width, 0, 1, len(self.ops), n3, n2, n1,
                                   0, 0, 0, 0, 0))
            dest.write(pack("<QQ", 0, len(register)))
            dest.write(register)
            cols = (self.ops, *self.groups[3], *self.groups[2], *self.groups[1])
            for kind, column in enumerate(cols, 1):
                itemsize = 1 if isinstance(column, bytearray) else column.itemsize
                dest.write(pack("<QQ", kind, len(column) * itemsize))
                if not reverse:
                    dest.write(column)
                    continue
                for high in range(len(column), 0, -(1 << 18)):
                    dest.write(column[max(0, high - (1 << 18)):high][::-1])
            for kind in (8, 9, 10):
                dest.write(pack("<QQ", kind, 0))
            dest.write(pack("<QQQ", 11, 8, 0))
        with path.open("rb") as src:
            sha = file_digest(src, "sha256").hexdigest()
        return {"sha256": sha, "qubits": self.width, "classical_bits": 0, "paid": n3,
                "instructions": len(self.ops), "bytes": path.stat().st_size,
                "operations": {"CCX": n3}}
