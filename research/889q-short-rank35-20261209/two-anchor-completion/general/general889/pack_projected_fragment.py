"""Compress each operand plane independently for a streaming full build."""
import argparse
from hashlib import sha256
from pathlib import Path

import zstandard as zstd

from splice_projected_trial import Fragment, HEADER, PACKED_FRAGMENT, PACKET


def pack(source, output):
    original = Fragment(source)
    if original.packed:
        raise ValueError("expected a native source fragment")
    with source.open("rb") as stream:
        header = stream.read(HEADER.size)
    expected = []
    pending = output.with_suffix(".pack.pending")
    if output.exists():
        raise FileExistsError(output)
    with pending.open("xb") as stream:
        stream.write(PACKED_FRAGMENT+header)
        for tag in range(1,10):
            slot = stream.tell()
            stream.write(PACKET.pack(tag,0))
            digest = sha256()
            with zstd.ZstdCompressor(level=3).stream_writer(stream,closefd=False) as plane:
                def emit(data):
                    digest.update(data)
                    plane.write(data)
                original.emit(tag,emit)
            expected.append(digest.digest())
            end = stream.tell()
            stream.seek(slot)
            stream.write(PACKET.pack(tag,end-slot-PACKET.size))
            stream.seek(end)
    packed = Fragment(pending)
    for tag, digest in enumerate(expected,1):
        check = sha256()
        packed.emit(tag,check.update)
        if check.digest() != digest:
            raise ValueError(f"packed plane {tag} does not reproduce the native bytes")
    pending.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    pack(args.source,args.output)
