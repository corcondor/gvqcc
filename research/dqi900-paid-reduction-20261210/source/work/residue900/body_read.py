"""Read just the decoder columns of the pinned whole 900Q KMB."""

import argparse
import ctypes as ct
import hashlib
from pathlib import Path
import struct

import numpy as np
import zstandard as zstd


PIN = '56db88890d55bfd41f303a8e9e6c1911374fa308c4cec6508ee7daa40af2234b'
MAGIC = bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
START = 201244041
N = 49446810
PACKET = struct.Struct('<QQ')


def col_lengths(hist):
    op = np.arange(256)
    arity = (op>>4)&3
    n, n1, n2, n3 = [int(hist.sum())] + [int(hist[arity==i].sum()) for i in (1,2,3)]
    return (n,*(4*n3 for _ in range(3)),*(4*n2 for _ in range(2)),4*n1,
            4*int(hist[(op&64)!=0].sum()),4*int(hist[(op&128)!=0].sum()))


def read_body(packed):
    h=hashlib.sha256()
    bank=[]
    registers={}
    with packed.open('rb') as z,zstd.ZstdDecompressor(max_window_size=1<<31).stream_reader(z) as raw:
        def block(n):
            b=raw.read(n)
            if len(b)!=n:
                raise ValueError('premature end of pinned KMB')
            h.update(b)
            return b

        def consume(n, collect=False, histogram=False):
            output=bytearray(n) if collect else None
            counts=np.zeros(256,dtype=np.int64) if histogram else None
            for off in range(0,n,1<<20):
                buf=block(min(1<<20,n-off))
                if collect:
                    output[off:off+len(buf)]=buf
                if histogram:
                    counts+=np.bincount(np.frombuffer(buf,np.uint8),minlength=256)
            return memoryview(output) if collect else counts

        header=struct.unpack('<16s4I9Q',block(104))
        if header[:4]!=(MAGIC,2,900,317479) or header[5]!=250789555:
            raise ValueError('unexpected full exact reference header')
        for _ in range(header[4]):
            tag,size=PACKET.unpack(block(16))
            if tag!=0:
                raise ValueError('expected register packet')
            data=block(size)
            name,n=struct.unpack_from('<II',data)
            registers[data[8:8+name].decode()]=struct.unpack_from(f'<{n}I',data,8+name)
        tag,size=PACKET.unpack(block(16))
        if tag!=1 or size!=header[5]:
            raise ValueError('expected opcode packet')
        before=col_lengths(consume(START,histogram=True))
        ops=consume(N,collect=True)
        bank.append(ops)
        middle=col_lengths(sum((np.bincount(np.frombuffer(ops[i:i+(1<<20)],np.uint8),minlength=256)
                                 for i in range(0,N,1<<20)),np.zeros(256,dtype=np.int64)))
        consume(size-START-N)
        for i in range(1,9):
            tag,size=PACKET.unpack(block(16))
            if tag!=i+1 or size<before[i]+middle[i]:
                raise ValueError('unexpected operand column')
            consume(before[i])
            bank.append(consume(middle[i],collect=True))
            consume(size-before[i]-middle[i])
        block(40)
        if raw.read(1) or h.hexdigest()!=PIN:
            raise ValueError('byte identity of the parent changed')
    return bank,registers


def find_public(packed, library, out):
    body,registers=read_body(packed)
    print('verified decoder columns',sum(map(len,body)),flush=True)
    known=np.ones(900,dtype=np.uint8)
    known[[x & 0x7fffffff for k in range(70) for x in registers[f'S{k}']]]=0
    fn=ct.CDLL(str(library.resolve())).scan_public
    fn.argtypes=[ct.POINTER(ct.c_void_p),ct.POINTER(ct.c_uint64),ct.c_uint32,ct.c_void_p,ct.c_wchar_p]
    fn.restype=ct.c_int
    addresses=(ct.c_void_p*9)(*(np.frombuffer(x,np.uint8).ctypes.data for x in body))
    sizes=(ct.c_uint64*9)(*map(len,body))
    if fn(addresses,sizes,900,known.ctypes.data,str(out.resolve())):
        raise ValueError('public-control scan failed')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent',type=Path)
    p.add_argument('dll',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    find_public(a.parent,a.dll,a.output)
