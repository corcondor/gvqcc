"""Verify the byte-for-byte equality of the full tape outside the short arm."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

SOURCE = Path(__file__).resolve().parents[1] / 'source'
sys.path[:0] = [str(SOURCE), str(SOURCE / 'runtime')]
from full_tape import CHUNK, HEADER, Reader, geometries, raw_tape
from measure import json_write
from splice_2abc import PARENT, SHORT_PUSH, SHORT_POP


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('receipts', type=Path)
    args = parser.parse_args()
    receipts = args.receipts
    layout = json.loads((receipts/'layout.json').read_text(encoding='utf-8'))
    build = json.loads((receipts/'build.json').read_text(encoding='utf-8'))
    cut, omit = map(geometries, (layout['prefix'],layout['removed']))
    if cut[1] != SHORT_PUSH+1 or omit[1] != SHORT_POP-SHORT_PUSH-1:
        raise ValueError('opcode cut changed')
    outside = hashlib.sha256()
    bytes_retained = 0
    with raw_tape(args.parent) as parent, raw_tape(args.candidate) as candidate:
        old, new = Reader(parent), Reader(candidate)
        a, b = HEADER.unpack(old.read(HEADER.size)), HEADER.unpack(new.read(HEADER.size))
        if a[:3] != b[:3] or a[4] != b[4] or b[3] != build['num_bits']:
            raise ValueError('circuit interface changed')
        old_sizes, new_sizes = map(geometries,(a[5:],b[5:]))

        def same(size):
            nonlocal bytes_retained
            while size:
                payload = old.read(min(CHUNK,size))
                if new.read(len(payload)) != payload:
                    raise ValueError('payload changed outside the short arm')
                outside.update(payload)
                bytes_retained += len(payload)
                size -= len(payload)

        for _ in range(a[4]):
            size = old.packet(0)
            new.packet(0,size)
            same(size)
        for k in range(1,10):
            old.packet(k,old_sizes[k])
            new.packet(k,new_sizes[k])
            short_size = layout['fragment_planes'][k-1]
            if new_sizes[k] != old_sizes[k]-omit[k]+short_size:
                raise ValueError('unexpected new payload geometry')
            same(cut[k])
            old.transfer(omit[k])
            new.transfer(short_size)
            same(old_sizes[k]-cut[k]-omit[k])
        for k in (10,11):
            size = old.packet(k)
            new.packet(k,size)
            same(size)
        if old.done() != PARENT or new.done() != build['sha256']:
            raise ValueError('unexpected KMB hash')
    receipt = dict(parent_sha256=PARENT,candidate_sha256=build['sha256'],
                   outside_sha256=outside.hexdigest(),outside_bytes=bytes_retained,
                   first_replaced=SHORT_PUSH+1,first_retained=SHORT_POP)
    json_write(receipts/'splice-audit.json',receipt)
    print(receipt,flush=True)


if __name__ == '__main__':
    main()
