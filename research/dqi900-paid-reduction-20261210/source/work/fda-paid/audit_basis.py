"""Recover the ledger baseline by its full digest and inspect its physical layout."""
import argparse
import hashlib
import json
import mmap
from pathlib import Path
import struct
import sys

import numpy as np


PIN = "fda70a921ab68e0fab06348d504b0e2c4d0ed922a83bce7b894356644811ef8c"
HEADER = struct.Struct("<16s4I9Q")
PACKET = struct.Struct("<QQ")
CHUNK = 4 << 20


class Tape:
    def __init__(self, source, size):
        self.source = source
        self.size = size
        self.header = HEADER.unpack_from(source)
        self.reg = {}
        self.planes = {}
        self.sections = []
        offset = HEADER.size
        while offset < size:
            tag, n = PACKET.unpack_from(source, offset)
            offset += PACKET.size
            if offset+n > size:
                raise ValueError("truncated KMB packet")
            self.sections.append((tag, offset, n))
            if tag == 0:
                count, width = struct.unpack_from("<II", source, offset)
                name = source[offset+8:offset+8+count].decode()
                self.reg[name] = struct.unpack_from(f"<{width}I", source, offset+8+count)
            elif tag <= 9:
                self.planes[tag] = memoryview(source)[offset:offset+n]
            offset += n
        if offset != size or self.header[1] != 2 or len(self.planes) != 9:
            raise ValueError("invalid complete KMB")
        self.ops = np.frombuffer(self.planes[1], dtype=np.uint8)
        self.operands = {i: np.frombuffer(self.planes[i], dtype="<u4") for i in range(2, 10)}

    @property
    def num_bits(self):
        return self.header[3]

    def geometry(self, cuts):
        out = {0: (0,) * 9}
        start = 0
        counters = np.zeros(256, np.int64)
        types = np.arange(256)
        for end in sorted(set(cuts)):
            if not start <= end <= len(self.ops):
                raise ValueError("invalid operation cut")
            for offset in range(start, end, CHUNK):
                counters += np.bincount(self.ops[offset:min(end, offset+CHUNK)], minlength=256)
            n3, n2, n1 = [4*int(counters[((types >> 4) & 3) == level].sum()) for level in (3, 2, 1)]
            m, c = [4*int(counters[(types & bit) != 0].sum()) for bit in (64, 128)]
            out[end] = (end, n3, n3, n3, n2, n2, n1, m, c)
            start = end
        return out


def load_baseline(project):
    old = project / "work" / "900q-score"
    sys.path.insert(0, str(old / "reuse"))
    import port_ledger

    memory = mmap.mmap(-1, 1_399_000_000)
    size = 0
    digest = hashlib.sha256()

    def copy(data):
        nonlocal size
        end = size + len(data)
        memory[size:end] = data
        digest.update(data)
        size = end

    build = port_ledger.emit(project / "outputs" / "submission.zip", old / "reuse" / "ledger-windows.json", copy)
    if digest.hexdigest() != PIN or build["sha256"] != PIN:
        raise ValueError("restored full tape differs from fda70a92")
    result = Tape(memory, size)
    if result.header[2:6] != (900, 693816, 4165, 159391007):
        raise ValueError("the pin does not have its expected dimensions")
    print(f"verified full fda70a92, {size:,} bytes", flush=True)
    return result, build


def audit(tape):
    hmr = np.flatnonzero((tape.ops & 127) == 80)
    paid = np.flatnonzero(np.isin(tape.ops & 127, [48, 49, 50]))
    quiet = []
    last = -1
    for offset in range(0, len(tape.ops), CHUNK):
        pcs = np.flatnonzero(tape.ops[offset:offset+CHUNK] & 48) + offset
        if not len(pcs):
            continue
        if pcs[0]-last > 50000:
            quiet.append((last+1, int(pcs[0])))
        gaps = np.flatnonzero(np.diff(pcs) > 50000)
        quiet.extend((int(pcs[i])+1, int(pcs[i+1])) for i in gaps)
        last = int(pcs[-1])
    if len(tape.ops)-last > 50000:
        quiet.append((last+1, len(tape.ops)))
    bounds = sorted({0, len(tape.ops), int(paid[0]), *(x for a in quiet for x in a)})
    hist = []
    depth = 0
    for start, end in zip(bounds, bounds[1:]):
        counts = np.bincount(tape.ops[start:end], minlength=256)
        row = dict(start=start, stop=end, incoming_depth=depth, pure_classical=not any(n for k,n in enumerate(counts) if k&48))
        depth += int(counts[129]-counts[1])
        row['outgoing_depth'] = depth
        hist.append(row)
    return dict(sha256=PIN, header=list(tape.header[1:]), quiet=quiet,
                first_paid=paid[:10].tolist(), first_hmr=hmr[:110].tolist(),
                intervals=hist, geometry=tape.geometry(bounds))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    tape, build = load_baseline(args.project)
    result = audit(tape)
    args.out.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({name: result[name] for name in ("quiet", "first_paid", "intervals")}), flush=True)
