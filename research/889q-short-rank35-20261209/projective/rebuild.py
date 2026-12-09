"""Replace both finite-row spans of the exact 47cc donor and compact their classical allocation."""
import argparse
from contextlib import contextmanager
import hashlib
import mmap
from pathlib import Path
import struct
import tempfile

import numpy as np
import zstandard as zstd

OLD = '47ccab249282521ff05dff9ca781e8cc4deb909dca51ebb025c78378f62ea96e'
ROW = 'c11efda4029e4dd939d8008b0a89521425a0a1ee94c9ca6e12a67815bd01c4f1'
NEW = '897879ff1693d17ebe75da243bc9c29d5f0ce4a1eb53610e38b5092cb3558e34'
BASE, OLD_BITS, NEW_BITS = 84488,823,36
FORWARD, REVERSE = (15587127,15736401),(45765554,45881750)
SPLIT = 921462
CATEGORY = (0,1,1,1,2,2,3,4,5)

@contextmanager
def mapped(path, expected):
    with tempfile.TemporaryFile() as raw:
        h=hashlib.sha256()
        with (zstd.open(path,'rb') if path.suffix=='.zst' else path.open('rb')) as source:
            while piece:=source.read(1<<20):
                h.update(piece);raw.write(piece)
        if h.hexdigest()!=expected:raise ValueError(f'wrong input digest {h.hexdigest()}')
        raw.flush()
        with mmap.mmap(raw.fileno(),0,access=mmap.ACCESS_READ) as data:
            yield data

class Tape:
    def __init__(self,data,cuts):
        self.data=data
        self.counts=struct.unpack_from('<9Q',data,32)
        self.packets={};cursor=104
        while cursor<len(data):
            tag,size=struct.unpack_from('<QQ',data,cursor)
            self.packets.setdefault(tag,[]).append((cursor+16,size))
            cursor+=16+size
        if cursor!=len(data):raise ValueError('truncated KMB')
        self.indices={};hist=np.zeros(256,dtype=np.int64)
        labels=np.arange(256)
        cursor=0
        source=self.packets[1][0][0]
        for cut in sorted({0,*cuts,self.counts[0]}):
            for i in range(cursor,cut,1<<20):
                count=min(1<<20,cut-i)
                hist+=np.bincount(np.frombuffer(data,np.uint8,count,source+i),minlength=256)
            self.indices[cut]=np.array([cut,*[hist[((labels>>4)&3)==j].sum() for j in (3,2,1)],
                                        hist[(labels&64)!=0].sum(),hist[(labels&128)!=0].sum()])
            cursor=cut

def build(parent,row,destination):
    with mapped(parent,OLD) as old,mapped(row,ROW) as fresh:
        p=Tape(old,[*FORWARD,*REVERSE]);r=Tape(fresh,[SPLIT])
        spans=[(p,0,FORWARD[0]),(r,0,SPLIT),(p,FORWARD[1],REVERSE[0]),
               (r,SPLIT,r.counts[0]),(p,REVERSE[1],p.counts[0])]
        new_counts=sum(t.indices[hi]-t.indices[lo] for t,lo,hi in spans)
        digest=hashlib.sha256()
        with tempfile.NamedTemporaryFile(dir=destination.parent,delete=False) as sink:
            pending=Path(sink.name)
            try:
                with zstd.ZstdCompressor(level=2).stream_writer(sink,closefd=False) as stream:
                    def emit(data):digest.update(data);stream.write(data)
                    emit(old[:24]+struct.pack('<I',85379-OLD_BITS+NEW_BITS)+old[28:32]+
                         struct.pack('<9Q',*new_counts,*p.counts[6:]))
                    for off,size in p.packets[0]:emit(old[off-16:off+size])
                    for tag,kind in enumerate(CATEGORY,1):
                        stride=1 if tag==1 else 4
                        emit(struct.pack('<QQ',tag,int(new_counts[kind])*stride))
                        for tape,lo,hi in spans:
                            off=tape.packets[tag][0][0]
                            begin=off+int(tape.indices[lo][kind])*stride
                            end=off+int(tape.indices[hi][kind])*stride
                            for i in range(begin,end,1<<20):
                                block=tape.data[i:min(end,i+(1<<20))]
                                if tag>=8:
                                    vals=np.frombuffer(block,'<u4')
                                    num=vals&0x7fffffff
                                    if tape is r:num=num+BASE
                                    else:num=np.where(num>=BASE+OLD_BITS,num-(OLD_BITS-NEW_BITS),num)
                                    block=((vals&0x80000000)|num).astype('<u4').tobytes()
                                elif tape is r and tag>=2:
                                    vals=np.frombuffer(block,'<u4')
                                    block=np.where(vals==874,864,vals).astype('<u4').tobytes()
                                emit(block)
                    for tag in (10,11):
                        for off,size in p.packets[tag]:emit(old[off-16:off+size])
                if digest.hexdigest()!=NEW:raise ValueError(f'wrong output digest {digest.hexdigest()}')
                sink.flush();pending.replace(destination)
            finally:pending.unlink(missing_ok=True)
        print(NEW, destination)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent',type=Path);parser.add_argument('row',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args()
    build(args.parent,args.row,args.output)
