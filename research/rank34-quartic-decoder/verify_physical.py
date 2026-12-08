#!/usr/bin/env python3
"""Independent bit-sliced replay of the serialized research KMBs.
Not KickMix and not an official DQI evaluation."""
import struct, json, hashlib
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
def packbits(a):
    return int.from_bytes(np.packbits(np.asarray(a,dtype=np.uint8),bitorder="little").tobytes(),"little")
def packwords(words):
    return [packbits((words[:,i]>>j)&1) for i in range(words.shape[1]) for j in range(12)]
def replay(path,q,c,n):
    data=path.read_bytes()
    assert data[:16].hex()=="d750c7d5c329d326e3cc9f6834f2b8bf"
    version,Q,B,nreg,*count=struct.unpack_from("<4I9Q",data,16)
    assert version==2 and Q==889 and B==49140 and len(q)==Q
    packets={}
    offset=104
    regs=0
    while offset<len(data):
        kind,size=struct.unpack_from("<QQ",data,offset);offset+=16
        assert offset+size<=len(data)
        if kind==0:regs+=1
        else:
            assert kind not in packets
            packets[kind]=memoryview(data)[offset:offset+size]
        offset+=size
    assert regs==nreg and len(packets[1])==count[0]
    streams={i:iter(np.frombuffer(packets[i],dtype="<u4").tolist()) for i in range(2,10)}
    phase=0;paid=0;all_lanes=(1<<n)-1
    for op in packets[1]:
        k=op&48
        if k==48:a,b,t=[next(streams[i]) for i in (2,3,4)]
        elif k==32:a,b=[next(streams[i]) for i in (5,6)]
        elif k==16:a=next(streams[7])
        else:raise ValueError(op)
        mask=c.get(next(streams[9]),0) if op&128 else all_lanes
        if op==17:q[a]^=mask
        elif op==33:q[b]^=q[a]&mask
        elif op==49:q[t]^=q[a]&q[b]&mask;paid+=1
        elif op==50:
            v=q[a]&(q[b]^q[t])&mask;q[b]^=v;q[t]^=v;paid+=1
        elif op==160:phase^=q[a]&q[b]&mask
        else:raise ValueError(op)
    assert all(next(x,None) is None for x in streams.values())
    return q,phase,dict(sha256=hashlib.sha256(data).hexdigest(),qubits=Q,ops=count[0],paid=paid,shots=n)
def gf_const(x,a):
    x=np.asarray(x,dtype=np.uint16).copy()
    z=np.zeros_like(x)
    while a:
        if a&1:z^=x
        x=(x<<1)^np.where(x&2048,0x1053,0).astype(np.uint16)
        a>>=1
    return z
def scalar(a,b):return int(gf_const(np.array([a]),b)[0])
def main():
    fixed=np.fromfile(ROOT/'fixed.bin',dtype='<u2').reshape(-1,4167)
    s=fixed[:,:70].copy()
    t=s.copy()
    t[:,2:]^=gf_const(s[:,1:-1],127^3125)^gf_const(s[:,:-2],scalar(127,3125))
    q0=packwords(s)+[0]*49
    q,phase,r=replay(ROOT/'raw_filter.kmb',q0.copy(),{},len(s))
    assert q==packwords(t)+[0]*49 and phase==0
    r.update(test='raw projection',value_errors=0,phase_errors=0,workspace_errors=0)
    print(json.dumps(r))
    h=np.fromfile(ROOT/'boundary_fixtures.bin',dtype='<u2').reshape(-1,74)
    # Independent mask probes, repeated on all raw-derived rank-35 cases.
    h=np.tile(h,(4,1));n=len(h)
    rng=np.random.default_rng(2026120902);m=rng.integers(0,4096,(n,3),dtype=np.uint16)
    # Test at least one all-zero and one nonzero dense mask for every cohort.
    m[:n//4]=0
    q0=packwords(h[:,:70])+[0]*48+[packbits(h[:,70])]
    c=dict(enumerate(packwords(m)))
    q,phase,r=replay(ROOT/'boundary_kernel.kmb',q0.copy(),c,n)
    exp=packbits([sum((int(x)&int(y)).bit_count() for x,y in zip(row,mask))&1 for row,mask in zip(h[:,71:74],m)])
    assert q==q0 and phase==exp
    r.update(test='projective cofactor phase query, NOT DQI phase',restore_errors=0,phase_errors=0,workspace_errors=0,public_mask_errors=0,unique_raw_derived_cases=n//4)
    print(json.dumps(r))
if __name__=='__main__':main()
