"""Verify that a projected trial replaced only the pinned short-arm bytes."""
import argparse
import hashlib
import json
from pathlib import Path

from splice_projected_trial import (CHUNK, HEADER, MAGIC, PACKET, PARENT, SHORT_END,
                                    SHORT_GUARD, SLOTS, Tape, geometries, parent_edits)
from full_tape import Reader, raw_tape


def audit(parent, candidate, expected, edits_path=None):
    with parent.open("rb") as original:
        if hashlib.file_digest(original, "sha256").hexdigest() != PARENT:
            raise ValueError("unexpected parent SHA-256")
    baseline = Tape(parent)
    start, stop = baseline.cursor(SHORT_GUARD + 1), baseline.cursor(SHORT_END)
    edits = parent_edits(edits_path,start[0],stop[0])
    intervals = sorted([*edits,(start,stop,None,None)],key=lambda edit:edit[0][0])
    with raw_tape(candidate) as source:
        stream = Reader(source)
        header = HEADER.unpack(stream.read(HEADER.size))
        if header[:5] != (MAGIC, 2, baseline.q, baseline.b+24, baseline.nreg):
            raise ValueError("replacement changed the registered interface")
        sizes = geometries(header[5:])

        def compare_bytes(offset, length):
            for i in range(0, length, CHUNK):
                n = min(CHUNK, length-i)
                if stream.read(n) != baseline.data[offset+i:offset+i+n]:
                    raise ValueError(f"gate data outside the short arm changed at base offset {offset+i}")

        register_bytes = baseline.packets[1][0] - PACKET.size - HEADER.size
        compare_bytes(HEADER.size, register_bytes)
        for tag, slot in enumerate(SLOTS, 1):
            offset, size = baseline.packets[tag]
            stride = 1 if tag == 1 else 4
            parent_change = sum(len(planes[tag])-stride*(last[slot]-first[slot])
                                for first,last,_,planes in edits)
            inserted = sizes[tag] - size + stride*(stop[slot]-start[slot]) - parent_change
            if inserted < 0:
                raise ValueError(f"replacement plane {tag} is shorter than its preserved ranges")
            stream.packet(tag, sizes[tag])
            cursor = offset
            for first,last,_,planes in intervals:
                compare_bytes(cursor,offset+stride*first[slot]-cursor)
                if planes is None:
                    stream.transfer(inserted)
                elif stream.read(len(planes[tag])) != planes[tag]:
                    raise ValueError(f"parent rewrite differs in plane {tag} at operation {first[0]}")
                cursor = offset+stride*last[slot]
            compare_bytes(cursor,offset+size-cursor)

        footer = baseline.packets[10][0] - PACKET.size
        compare_bytes(footer, len(baseline.data)-footer)
        sha = stream.done()
        if sha != expected:
            raise ValueError(f"replacement SHA-256 differs: {sha}")
        rewritten_before = sum(last[0]-first[0] for first,last,_,_ in edits if last[0] <= start[0])
        rewritten_after = sum(last[0]-first[0] for first,last,_,_ in edits if first[0] >= stop[0])
        return dict(parent_sha256=PARENT, sha256=sha, qubits=header[2], raw_bytes=stream.size,
                    instructions=header[5], unchanged_prefix_instructions=start[0]-rewritten_before,
                    unchanged_suffix_instructions=len(baseline.ops)-stop[0]-rewritten_after,
                    outside_short_rewrites=len(edits),
                    register_definitions_and_unmodified_gate_planes_equal=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("expected")
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--parent-edits", type=Path)
    args = parser.parse_args()
    result = audit(args.parent, args.candidate, args.expected,args.parent_edits)
    args.receipt.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(result, flush=True)
