"""Build the raw→right-carriers boundary and a whole S/E-ABI DQI tape."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path
import json
import struct
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"physical"))
import generate as g


HEADER = struct.Struct("<16s4I9Q")
PACKET = struct.Struct("<2Q")
CHUNK = 1 << 20


class Columns:
    def __init__(self, path):
        self.path = path
        self.columns = {}
        with path.open("rb") as f:
            self.h = HEADER.unpack(f.read(HEADER.size))
            if self.h[1] != 2 or self.h[-2:] != (0, 0):
                raise ValueError("only untagged KMB v2 is supported")
            for _ in range(self.h[4]):
                kind, length = PACKET.unpack(f.read(PACKET.size))
                if kind != 0:
                    raise ValueError("register packet out of order")
                f.seek(length, 1)
            self.register_end = f.tell()
            for i in range(1, 12):
                kind, length = PACKET.unpack(f.read(PACKET.size))
                if kind != i:
                    raise ValueError("invalid KMB column")
                self.columns[i] = f.tell(), length
                f.seek(length, 1)
            if f.tell() != path.stat().st_size or self.columns[10][1] != 0:
                raise ValueError("unexpected KMB data")

    def register_bytes(self):
        with self.path.open("rb") as f:
            f.seek(HEADER.size)
            return f.read(self.register_end - HEADER.size)

    def copy(self, kind, writer, reverse):
        offset, length = self.columns[kind]
        if not length:
            return
        if not reverse:
            with self.path.open("rb") as f:
                f.seek(offset)
                for pos in range(0, length, CHUNK):
                    writer.write(f.read(min(CHUNK, length-pos)))
            return
        dtype = np.dtype("u1" if kind == 1 else "<u4")
        n = length // dtype.itemsize
        column = np.memmap(self.path, mode="r", dtype=dtype, offset=offset, shape=(n,))
        for high in range(n, 0, -CHUNK):
            writer.write(column[max(0, high-CHUNK):high][::-1].tobytes())
        del column


def join(path, abi, chunks):
    # There are no measurements or classical writes in a reversed segment.
    for part, reverse in chunks:
        if reverse and (part.columns[8][1] or part.columns[9][1]):
            raise ValueError("classically controlled segment cannot be reversed")
    ops, three, two, one, bit, cond, angle, infos, chars = [
        sum(part.h[5+i] for part, _ in chunks) for i in range(9)
    ]
    if angle or infos or chars:
        raise ValueError("segment carries unexpected angle or tag data")
    classical_bits = max(part.h[3] if part.columns[8][1] or part.columns[9][1] else 49140
                         for part, _ in chunks)
    with path.open("wb") as stream:
        stream.write(HEADER.pack(abi.h[0], 2, 889, classical_bits, abi.h[4],
                                 ops, three, two, one, bit, cond, 0, 0, 0))
        stream.write(abi.register_bytes())
        for kind in range(1, 11):
            stream.write(PACKET.pack(kind, sum(p.columns[kind][1] for p, _ in chunks)))
            for part, reverse in chunks:
                part.copy(kind, stream, reverse)
        stream.write(PACKET.pack(11, 8))
        stream.write(b"\0"*8)
    with path.open("rb") as stream:
        sha = file_digest(stream, "sha256").hexdigest()
    return {"sha256": sha, "bytes": path.stat().st_size, "ops": ops, "paid_static": three}


def regroup(tape):
    """Move [N_0,D_1,N_1,D_2,...] to [N_0,N_1,...,D_1,D_2,...]."""
    from_to = {2*i: i for i in range(35)}
    from_to.update({2*i+1: 35+i for i in range(35)})
    seen = set()
    for i in range(70):
        if i in seen:
            continue
        seen.add(i)
        j = from_to[i]
        while i != j:
            seen.add(j)
            for k in range(12):
                g.qswap(tape, 12*i+k, 12*j+k)
            j = from_to[j]


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--prefix-only", action="store_true")
    args = p.parse_args()
    root = args.root
    boundary = []
    regroup(boundary)
    boundary.extend(reversed(g.numerator()))
    boundary.extend(g.clear_padding_shift())  # XOR valuation into the zero control
    boundary.extend(reversed(g.carrier_to_locator(g.evaluate_frame(g.B), use_ring_scaling=False)))
    extra = root/"right_boundary.kmb"
    measure = g.emit(extra, boundary, 889, 0)
    rational = Columns(root/"rational.kmb")
    adapter = Columns(extra)
    fwd = [(rational, False), (adapter, False)]
    to_pn = [(adapter, True)]
    receipt = {"boundary_adapter": measure,
               "raw_to_right": join(root/"raw_to_right.kmb", rational, fwd)}
    if not args.prefix_only:
        phase = Columns(root/"phase.kmb")
        # The right coefficients and degree are a real, inspectable cut.
        # Treat the adapter as the exact isomorphism to the phase-stage input.
        receipt["full"] = join(root/"full_right_roundtrip.kmb", rational,
                               fwd+to_pn+[(phase,False),(adapter,False),
                                          (adapter,True),(rational,True)])
    (root/"circuit_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
