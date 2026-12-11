"""Stream the SHA-pinned 900Q KMB through the exact classical deletion plan."""

import argparse
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path
import struct

import numpy as np
import zstandard as zstd


PACKET = struct.Struct("<QQ")
CHUNK = 4 << 20


def apply(source, emit, manifest):
    old, new = hashlib.sha256(), hashlib.sha256()

    def read(size):
        data=source.read(size)
        if len(data)!=size:
            raise EOFError("truncated parent KMB")
        old.update(data)
        return data

    def write(data):
        new.update(data)
        emit(data)

    def copy(size):
        for offset in range(0,size,CHUNK):
            write(read(min(CHUNK,size-offset)))

    header = bytearray(read(104))
    nreg = struct.unpack_from("<I",header,28)[0]
    for i,tag in enumerate((1,2,5,7,8,9)):
        size=manifest["sizes"][str(tag)]
        struct.pack_into("<Q",header,32+8*i,size//(1 if tag==1 else 4))
    write(header)
    for expected in [0]*nreg+list(range(1,12)):
        tag,size=PACKET.unpack(read(16))
        if tag!=expected:
            raise ValueError("unexpected parent packet")
        if tag not in range(1,10):
            write(PACKET.pack(tag,size))
            copy(size)
            continue
        final=manifest["sizes"][str(tag)]
        write(PACKET.pack(tag,final))
        cursor,removed=0,0
        for left,stride,count,skip,width in manifest["deletions"][str(tag)]:
            end=left+stride*count
            if not (cursor<=left<=end<=size and count>0 and 0<=skip<skip+width<=stride):
                raise ValueError("invalid classical deletion record")
            copy(left-cursor)
            rows=max(1,CHUNK//stride)
            for pos in range(0,count,rows):
                data=read(min(rows,count-pos)*stride)
                if width==stride:
                    continue
                array=np.frombuffer(data,np.uint8).reshape(-1,stride)
                write(np.concatenate((array[:,:skip],array[:,skip+width:]),axis=1).tobytes())
            removed+=count*width
            cursor=end
        copy(size-cursor)
        if size-removed!=final:
            raise ValueError("classical deletions give the wrong KMB packet size")
    if source.read(1) or old.hexdigest()!=manifest["parent_sha256"]:
        raise ValueError("parent KMB SHA-256 differs")
    if new.hexdigest()!=manifest["sha256"]:
        raise ValueError("compacted KMB SHA-256 differs")
    return new.hexdigest()


def rebuild(parent, recipe, output=None):
    manifest=json.loads(recipe.read_text(encoding="utf-8"))
    pending=output.with_suffix(output.suffix+".partial") if output is not None else None
    created=False
    try:
        with ExitStack() as stack:
            source=stack.enter_context(parent.open("rb"))
            if parent.suffix==".zst":
                source=stack.enter_context(zstd.ZstdDecompressor(max_window_size=1<<30).stream_reader(source))
            emit=lambda _:None
            if output is not None:
                if output.exists():
                    raise FileExistsError(output)
                sink=stack.enter_context(pending.open("xb"))
                created=True
                if output.suffix==".zst":
                    settings=zstd.ZstdCompressionParameters.from_level(3,window_log=29,enable_ldm=True)
                    sink=stack.enter_context(zstd.ZstdCompressor(compression_params=settings).stream_writer(sink))
                emit=sink.write
            sha=apply(source,emit,manifest)
        if created:
            pending.rename(output)
        return sha
    finally:
        if created:
            pending.unlink(missing_ok=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("recipe",type=Path)
    parser.add_argument("output",type=Path,nargs="?")
    args=parser.parse_args()
    print(rebuild(args.parent,args.recipe,args.output))
