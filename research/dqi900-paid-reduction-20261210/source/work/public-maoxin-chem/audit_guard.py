"""Reconstruct and account for the notebook's DQI guard without writing a raw KMB."""
import base64
from collections import Counter
import hashlib
from io import BytesIO
import json
import lzma
import struct
import zlib

import numpy as np

from audit_loader import HERE, manifest, public_dataset_file


def inspect(pin, packed):
    first = iter(sorted(pin["dqi_patch"]["diff"]))
    edit = next(first, None)
    splices = json.loads(zlib.decompress(base64.b64decode(pin["guard"]["b64"])))
    raw_sha, before_sha, after_sha = (hashlib.sha256() for _ in range(3))
    position = 0
    histogram = Counter()
    operation_edits = []
    with lzma.LZMAFile(BytesIO(packed)) as source:
        def read(length):
            nonlocal edit, position
            data = bytearray(source.read(length))
            if len(data) != length:
                raise ValueError("truncated DQI tape")
            raw_sha.update(data)
            end = position + length
            while edit is not None and edit[0] < end:
                at, old, new = edit
                if at < position or data[at-position] != old:
                    raise ValueError("the first DQI patch does not match")
                data[at-position] = new
                edit = next(first, None)
            before_sha.update(data)
            position = end
            return data

        a, b, frame = splices[0]
        if [a, b] != [0, 104]:
            raise ValueError("expected a replacement KMB header")
        old = read(104)
        new = base64.b64decode(frame)
        head = struct.unpack("<16s4I9Q", old)
        result = struct.unpack("<16s4I9Q", new)
        after_sha.update(new)
        op_start = splices[1][1]
        op_end = op_start + head[5]
        captures = []
        for a, b, _ in splices:
            if op_start <= a < op_end:
                lo, hi = a-12, b+14
                if captures and lo <= captures[-1][1]:
                    captures[-1][1] = max(captures[-1][1], hi)
                else:
                    captures.append([lo, hi, bytearray()])

        def capture(data):
            begin = position - len(data)
            for lo, hi, raw in captures:
                if lo < position and begin < hi:
                    raw.extend(data[max(begin,lo)-begin:min(position,hi)-begin])

        total = 0
        for a,b,frame in splices[1:]:
            if a < position or b < a:
                raise ValueError("overlapping guarded DQI splices")
            while position < a:
                data = read(min(a-position, 4 << 20))
                after_sha.update(data)
                capture(data)
            old = read(b-a)
            capture(old)
            new = base64.b64decode(frame)
            after_sha.update(new)
            total += len(new)-len(old)
            if op_start <= a < op_end:
                histogram.subtract(old)
                histogram.update(new)
                operation_edits.append(dict(pc=a-op_start, old=bytes(old).hex(), new=new.hex()))

        while raw := source.read(4 << 20):
            raw_sha.update(raw)
            before_sha.update(raw)
            after_sha.update(raw)
        if edit is not None or (raw_sha.hexdigest(), before_sha.hexdigest(), after_sha.hexdigest()) != (
                pin["dqi_sha"], pin["dqi_patch"]["sha"], pin["guard"]["sha"]):
            raise ValueError("the reconstructed complete DQI hashes do not match")
    return dict(parent=before_sha.hexdigest(), candidate=after_sha.hexdigest(),
                width=head[2], parent_instructions=head[5], candidate_instructions=result[5],
                parent_paid=head[6], candidate_paid=result[6], byte_growth=total,
                opcode_changes={f"{key:02x}": value for key,value in sorted(histogram.items()) if value},
                edits=operation_edits,
                original_windows=[dict(pc=lo-op_start, opcodes=raw.hex()) for lo,_,raw in captures])


def streams(pin, packed, guarded):
    """Yield published bytes after the sparse, independently checked edits."""
    edits = ([(a, b, base64.b64decode(data)) for a,b,data in json.loads(
        zlib.decompress(base64.b64decode(pin["guard"]["b64"])))] if guarded else [])
    scalar = iter(sorted(pin["dqi_patch"]["diff"]))
    item = next(scalar, None)
    offset = 0
    with lzma.LZMAFile(BytesIO(packed)) as unpacked:
        def patched(data):
            nonlocal item, offset
            stop = offset + len(data)
            payload = bytearray(data)
            while item is not None and item[0] < stop:
                loc, old, new = item
                if not offset <= loc < stop or payload[loc-offset] != old:
                    raise ValueError("incorrect byte replacement in KMB")
                payload[loc-offset] = new
                item = next(scalar, None)
            offset = stop
            return payload
        for a, b, data in edits:
            while offset < a:
                chunk = unpacked.read(min(a-offset, 4 << 20))
                if not chunk:
                    raise ValueError("truncated source before the next guarded edit")
                yield patched(chunk)
            if offset != a:
                raise ValueError("overlapping KMB splice")
            old = unpacked.read(b-a)
            if len(old) != b-a:
                raise ValueError("truncated source inside a guarded edit")
            patched(old)
            if data:
                yield data
        while data := unpacked.read(4 << 20):
            yield patched(data)


class ChunkReader:
    def __init__(self, iterator):
        self.iterator = iter(iterator)
        self.hold = memoryview(b"")

    def transfer(self, count, store):
        while count:
            if not self.hold:
                self.hold = memoryview(next(self.iterator))
            width = min(count, len(self.hold))
            if store is not None:
                store.extend(self.hold[:width])
            self.hold = self.hold[width:]
            count -= width

    def read(self, count):
        result = bytearray()
        self.transfer(count, result)
        return result


def address_windows(pin, packed, windows, guarded):
    stream = ChunkReader(streams(pin, packed, guarded))
    header = struct.unpack("<16s4I9Q", stream.read(104))
    for _ in range(header[4]):
        tag, count = struct.unpack("<QQ", stream.read(16))
        if tag:
            raise ValueError("expected a quantum register declaration")
        stream.transfer(count, None)
    kind, count = struct.unpack("<QQ", stream.read(16))
    if kind != 1 or count != header[5]:
        raise ValueError("expected physical KMB opcodes")
    features = np.array([[((op >> 4) & 3) == (3 if i < 3 else 2 if i < 5 else 1) if i < 6
                          else bool(op & (64 if i == 6 else 128)) for op in range(256)]
                         for i in range(8)], dtype=np.int64)
    previous = 0
    total = np.zeros(8, dtype=np.int64)
    ops = []
    offsets = []
    for start, stop in windows:
        gap = start - previous
        if gap < 0:
            raise ValueError("unordered KMB probe intervals")
        while gap:
            width = min(gap, 4 << 20)
            code = np.frombuffer(stream.read(width), dtype=np.uint8)
            total += features @ np.bincount(code, minlength=256)
            gap -= width
        raw = stream.read(stop-start)
        first = total.copy()
        total += features @ np.bincount(np.frombuffer(raw,dtype=np.uint8), minlength=256)
        offsets.append(tuple(zip(first.tolist(), total.tolist(), strict=True)))
        ops.append(raw)
        previous = stop
    stream.transfer(header[5]-previous, None)
    operands = [[] for _ in windows]
    for i in range(8):
        tag, count = struct.unpack("<QQ", stream.read(16))
        if tag != i+2:
            raise ValueError("unexpected KMB plane")
        previous = 0
        for index, span in enumerate(offsets):
            a,b = [4*x for x in span[i]]
            stream.transfer(a-previous, None)
            operands[index].append(iter(struct.unpack(f"<{(b-a)//4}I", stream.read(b-a))))
            previous = b
        stream.transfer(count-previous, None)
    decoded = []
    for (start, stop), opcode, args in zip(windows, ops, operands, strict=True):
        rows = []
        for raw in opcode:
            slots = ((), (5,), (3, 4), (0, 1, 2))[raw >> 4 & 3]
            q = [next(args[i]) for i in slots]
            m = next(args[6]) if raw & 64 else None
            bit = next(args[7]) if raw & 128 else None
            rows.append([raw, q, m, bit])
        decoded.append(dict(begin=start, end=stop, gates=rows))
    return decoded


def extract_sites(pin, packed, opcode_edits):
    clusters = []
    for row in opcode_edits:
        pc = row["pc"]
        if not clusters or pc-clusters[-1][-1]["pc"] > 900:
            clusters.append([])
        clusters[-1].append(row)
    before, after = [], []
    shift = 0
    for cluster in clusters:
        start, stop = cluster[0]["pc"] - 48, cluster[-1]["pc"] + 40
        before.append((start,stop))
        old_shift = shift
        shift += sum((len(r["new"])-len(r["old"]))//2 for r in cluster)
        after.append((start+old_shift,stop+shift))
    views = zip(address_windows(pin, packed, before, False), address_windows(pin, packed, after, True), strict=True)
    return [dict(parent=old, guarded=new, edits=cluster) for (old,new),cluster in zip(views,clusters,strict=True)]


if __name__ == "__main__":
    config = manifest(HERE / "qcc-33-632-3-220-ccx-chemistry-loader.ipynb")
    xz = config["dqi_xz"]
    packed = public_dataset_file("konradbhopenottaken", "qcc-light-mu-selector-dqi", "dqi_3fb3bafb.kmb.xz",
                                 xz["size"], xz["sha"])
    receipt = inspect(config, packed)
    (HERE / "guard-audit.json").write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({k:v for k,v in receipt.items() if k not in ("edits", "original_windows")}), flush=True)
    sites = extract_sites(config, packed, receipt["edits"])
    (HERE / "guard-sites.json").write_text(json.dumps(sites, separators=(",", ":"))+"\n", encoding="utf-8")
    print("decoded guarded sections", len(sites), flush=True)
