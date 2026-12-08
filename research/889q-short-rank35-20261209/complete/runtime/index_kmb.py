"""Create a seekable sequence of ordinary Zstandard frames with the same canonical KMB."""
import hashlib
import json
import os
from pathlib import Path
import struct
import sys
import tempfile

import zstandard as zstd


def convert(src, target, index, expected):
    page=524288
    sha=hashlib.sha256()
    compressor=zstd.ZstdCompressor(level=2,write_content_size=True)
    arrays=[]
    with zstd.open(src,'rb') as r, tempfile.NamedTemporaryFile(dir=target.parent) as out:
        def take(n):
            b=r.read(n)
            if len(b)!=n:raise EOFError(n)
            sha.update(b)
            return b
        def frame(raw):
            offset=out.tell()
            compressed=compressor.compress(raw)
            out.write(compressed)
            return offset,len(compressed),len(raw)
        header=take(104)
        metadata=bytearray(header)
        while True:
            h=take(16);tag,size=struct.unpack('<QQ',h);metadata.extend(h)
            if tag in range(1,10):
                frame(metadata);metadata.clear()
                entries=[frame(take(min(page,size-i))) for i in range(0,size,page)]
                if size>=page:arrays.append((size,entries))
            else:
                metadata.extend(take(size))
            if tag==11:break
        if metadata:frame(metadata)
        if r.read(1) or sha.hexdigest()!=expected:raise ValueError('unexpected canonical KMB')
        out.flush();os.link(out.name,target)
    with index.open('xb') as ix:
        ix.write(struct.pack('<I',len(arrays)))
        for size,entries in arrays:
            ix.write(struct.pack('<QI',size,len(entries)))
            for entry in entries:ix.write(struct.pack('<QII',*entry))
    return {'sha256':expected,'blocks':sum(len(e) for _,e in arrays),'compressed_bytes':target.stat().st_size}

if __name__=='__main__':
    print(json.dumps(convert(*map(Path,sys.argv[1:4]),sys.argv[4])))
