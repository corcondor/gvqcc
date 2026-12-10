"""Replace the guarded short body of the real 2abc4bb8 DQI tape.

The replacement is a whole standalone KMB on q0..q888 and public
b0..b49139. Its private classical wires are moved above the parent.
It must leave the public registers and all work wires restored, and
return the desired phase. This tool checks structure, not semantics.
"""
import argparse
import hashlib
import json
import os
import struct
from pathlib import Path

import numpy as np
import zstandard as zstd

HEADER = struct.Struct("<16s4I9Q")
PACKET = struct.Struct("<QQ")
MAGIC = bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
PARENT_SHA = "2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e"
PUSH, POP = 177915679, 179492671
PUBLIC = 49140
def geometry(n):
    return tuple(k*n[i] for i,k in ((0,1),(1,4),(1,4),(1,4),(2,4),(2,4),(3,4),(4,4),(5,4)))

def lengths(ops):
    a = (ops >> 4) & 3
    return [len(ops), (a == 3).sum(), (a == 2).sum(), (a == 1).sum(),
            (((ops & 64) != 0) & ((ops & 127) != 6) & ((ops & 127) != 7)).sum(),
            ((ops & 128) != 0).sum(), 0, 0, 0]

def packbits_equal(a,b):
    return np.array_equal(a,b)

class Tape:
    def __init__(self,path):
        self.data=np.memmap(path, dtype='u1', mode='r'); self.path=path
        magic,v,self.q,self.b,self.r,*self.n=HEADER.unpack_from(self.data)
        if magic!=MAGIC or v!=2 or any(self.n[6:]): raise ValueError("unsupported KMB")
        p=HEADER.size
        for _ in range(self.r):
            k,n=PACKET.unpack_from(self.data,p)
            if k!=0 or n<8: raise ValueError("invalid register record")
            p+=16+n
        self.reg=self.data[HEADER.size:p]
        self.planes=[]
        for i,n in enumerate(geometry(self.n),1):
            if PACKET.unpack_from(self.data,p)!=(i,n): raise ValueError("invalid plane")
            self.planes.append(self.data[p+16:p+16+n]);p+=16+n
        self.footer=self.data[p:]
        if self.footer.tobytes()!=PACKET.pack(10,0)+PACKET.pack(11,8)+bytes(8):
            raise ValueError("unexpected footer")
        self.ops=self.planes[0]

def cut(s):
    # Avoid allocating masks for the entire 179 million operations.
    counts=np.zeros(9,dtype='int64')
    for k in range(0,len(s),1<<20): counts+=lengths(s[k:k+(1<<20)])
    return np.array(geometry(counts),dtype='int64')

def validate_kernel(k,parent):
    if k.q!=parent.q or k.b<PUBLIC or k.r!=parent.r or not packbits_equal(k.reg,parent.reg):
        raise ValueError("kernel register ABI mismatch")
    if not np.array_equal(cut(k.ops),geometry(k.n)):
        raise ValueError("kernel opcode/operand count mismatch")
    cond=k.planes[-1].view('<u4')
    test=k.ops[(k.ops&127)==1]
    nesting=np.cumsum(np.where(test==129,1,-1),dtype='int64')
    if len(nesting) and (nesting[-1]!=0 or nesting.min()<0):
        raise ValueError("kernel conditional stack unbalanced")
    if any(np.any(p.view('<u4')>=k.q) for p in k.planes[1:7]):
        raise ValueError("kernel quantum operand out of range")
    if any(np.any(p.view('<u4')>=k.b) for p in k.planes[7:]):
        raise ValueError("kernel classical operand out of range")

def write(parent_path,out,kernel_path=None):
    p=Tape(parent_path)
    if hashlib.sha256(p.data).hexdigest()!=PARENT_SHA: raise ValueError("wrong parent SHA")
    if p.q!=889 or p.ops[PUSH]!=129 or p.ops[POP]!=1: raise ValueError("unexpected short guard")
    a=cut(p.ops[:PUSH+1]); old=cut(p.ops[PUSH+1:POP]); b=a+old
    guard=int(p.planes[-1].view('<u4')[a[-1]//4-1])
    if guard!=217934: raise ValueError(f"wrong guard b{guard}")
    k=Tape(kernel_path) if kernel_path else None
    add_b=0
    if k is not None:
        validate_kernel(k,p)
        add_b=k.b-PUBLIC
    removed=lengths(p.ops[PUSH+1:POP])
    add=removed if k is None else [x+y for x,y in zip(k.n,(1,0,0,0,1,0,0,0,0))]
    dims=[v-n+w for v,n,w in zip(p.n,removed,add)]
    lengths_new=geometry(dims)
    if p.b+add_b>=2**32: raise ValueError("classical register overflow")
    tmp=out.with_name(out.name+'.part')
    h=hashlib.sha256()
    try:
        with tmp.open('wb') as fd:
            with zstd.ZstdCompressor(level=3,threads=4).stream_writer(fd,closefd=False) as z:
                def emit(x):
                    h.update(x); z.write(x)
                def chunks(s):
                    for i in range(0,len(s),4<<20): emit(s[i:i+(4<<20)])
                emit(HEADER.pack(MAGIC,2,p.q,p.b+add_b,p.r,*dims))
                chunks(p.reg)
                for i,(s,start,stop,final) in enumerate(zip(p.planes,a,b,lengths_new),1):
                    emit(PACKET.pack(i,final));chunks(s[:start])
                    if k is None: chunks(s[start:stop])
                    elif i<8: chunks(k.planes[i-1])
                    else:
                        t=k.planes[i-1].view('<u4')
                        for j in range(0,len(t),1<<20):
                            x=t[j:j+(1<<20)].copy()
                            x[x>=PUBLIC]+=p.b-PUBLIC
                            emit(x)
                    if k is not None and i == 1: emit(bytes([64]))
                    if k is not None and i == 8: emit(struct.pack("<I",p.b+add_b-1))
                    chunks(s[stop:])
                chunks(p.footer)
        new=h.hexdigest()
        if k is None and new!=PARENT_SHA: raise ValueError("identity round-trip not byte-exact")
        os.replace(tmp,out)
    finally:
        tmp.unlink(missing_ok=True)
    return {"parent_raw_sha256":PARENT_SHA,"raw_sha256":new,"guard":guard,
            "start_inclusive":PUSH+1,"end_exclusive":POP,"qubits":p.q,
            "classical_bits":p.b+add_b,"ops":int(dims[0]),"identity_test":k is None}

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("parent",type=Path,help="uncompressed KMB")
    ap.add_argument("output",type=Path,help="output .kmb.zst")
    ap.add_argument("--short-kernel",type=Path,help="uncompressed full-register kernel; no option checks identity")
    a=ap.parse_args()
    print(json.dumps(write(a.parent,a.output,a.short_kernel),indent=2))
