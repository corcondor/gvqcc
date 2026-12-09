"""Inspect physical KMB v2 streams, re-encode exact contiguous gate intervals."""
import mmap
import os
import struct
import numpy as np


class Tape:
    def __init__(self, path):
        self.file = open(path, 'rb')
        self.data = mmap.mmap(self.file.fileno(), 0, access=mmap.ACCESS_READ)
        head = struct.unpack_from('<4I9Q', self.data, 16)
        version, self.q, self.b, self.nreg, *self.counts = head
        if version != 2:
            raise ValueError("KMB version 2 required")
        self.packets = {}
        off = 104
        while off < len(self.data):
            kind, size = struct.unpack_from('<QQ', self.data, off)
            if kind:
                self.packets[kind] = (off + 16, size)
            off += 16 + size
        self.ops = self.stream(1)
        self.tcache = {0: np.zeros(256,dtype='i8')}

    def stream(self, kind):
        offset, size = self.packets[kind]
        dtype = 'B' if kind==1 else '<u4'
        return np.frombuffer(self.data,dtype=dtype,count=size//np.dtype(dtype).itemsize,offset=offset)

    def frequencies(self, stop):
        if stop not in self.tcache:
            start = max(x for x in self.tcache if x<stop)
            value = self.tcache[start].copy()
            for j in range(start,stop,500_000):
                value += np.bincount(self.ops[j:min(stop,j+500_000)],minlength=256)
            self.tcache[stop] = value
        return self.tcache[stop]

    def cursor(self,stop):
        counts=self.frequencies(stop)
        k=np.arange(256)
        by_width=[counts[(k&48)==16*j].sum().item() for j in range(4)]
        return [stop,by_width[3],by_width[2],by_width[1],counts[(k&64)!=0].sum().item(),counts[k>=128].sum().item()]

    def split(self, lo,hi,path, active=None):
        active=active or {}
        a,b=self.cursor(lo),self.cursor(hi)
        for pos in (lo,hi):
            f=self.frequencies(pos)
            if f[129]-f[1] != int(pos in active):
                raise ValueError(f"cannot split an active control at {pos}")
        if self.counts[6:]!=[0,0,0]:
            raise ValueError("only untagged, angle-free circuits supported")
        counts=[y-x for x,y in zip(a,b,strict=True)]
        with open(path,'wb') as out:
            out.write(self.data[:32])
            padded=counts.copy()
            for j in (0,3,5): padded[j]+=2
            padded[0]+=int(lo in active)+int(hi in active)
            padded[5]+=int(lo in active)
            out.write(struct.pack('<9Q',*padded,0,0,0))
            out.write(self.data[104:self.packets[1][0]-16])
            for kind,slot in enumerate([0,1,1,1,2,2,3,4,5],1):
                width=1 if kind==1 else 4
                offset=self.packets[kind][0]+a[slot]*width
                size=counts[slot]*width
                extra={1:bytes([145,145]),7:struct.pack('<2I',self.q-1,self.q-1),9:struct.pack('<2I',self.b-1,self.b-1)}.get(kind,b'')
                prefix = {1:bytes([129]),9:struct.pack('<I',active[lo])}.get(kind,b'') if lo in active else b''
                suffix = bytes([1]) if hi in active and kind==1 else b''
                out.write(struct.pack('<QQ',kind,size+len(prefix)+len(suffix)+len(extra)))
                out.write(prefix)
                for j in range(0,size,2**20):
                    out.write(self.data[offset+j:offset+min(j+2**20,size)])
                out.write(suffix)
                out.write(extra)
            for kind in (10,11):
                offset,size=self.packets[kind]
                out.write(self.data[offset-16:offset+size])

    def tags(self):
        offset,size=self.packets[11]
        n=struct.unpack_from('<Q',self.data,offset)[0]
        ends=struct.unpack_from('<'+'Q'*n,self.data,offset+8)
        offset+=8+8*n
        tag_indices=np.flatnonzero(self.ops==6)
        tags = {}
        for start,end,i in zip([0]+list(ends),ends,tag_indices):
            name=self.data[offset+start:offset+end].decode()
            if name in tags:name+=f" @gate {i}"
            tags[name]=int(i)
        return tags
