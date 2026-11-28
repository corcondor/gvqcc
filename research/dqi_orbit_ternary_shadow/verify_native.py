"""Native SDK replay of the actual six physical blocks (normalized wire IDs).
All eight reachable control masks x all 128 quantum basis inputs. No full-tape SDK claim."""
import base64,struct,zlib,hashlib,json
from pathlib import Path
import numpy as np
import kickmix as km
from importlib.metadata import version
assert version("kickmix")=="1.0.0"
D=Path(__file__).parent
raw=zlib.decompress(base64.b64decode((D/"physical_blocks.b64").read_text()))
assert len(raw)==31356
def emit(data,n,name):
    ops=bytearray();a=[[] for _ in range(10)]
    def put(op,u,v,t,b,c):
        ops.append(op);q=(op&48)>>4;k=op&127
        if q==3:a[2].append(u);a[3].append(v);a[4].append(t)
        elif q==2:a[5].append(u);a[6].append(v)
        elif q==1:a[7].append(u)
        if op&64 and k not in (6,7):a[8].append(b)
        if op&128:a[9].append(c)
    for op,u,v,t,b,c in struct.iter_unpack("6B",data):
        if op&128 and c&128:
            put(65,0,0,0,45,0)
            put(192,0,0,0,45,c&127)
            c=45
        put(op,u,v,t,b,c)
    assert len(data)==6*n
    put(64,0,0,0,45,0)
    # Same harmless two-X and two-bit-flip markers on both circuits; these
    # ensure declared quantum/classical widths even when a line is unused.
    ops.extend([17,17,66,66]);a[7].extend([6,6]);a[8].extend([44,44])
    def pkt(t,b):return struct.pack("<QQ",t,len(b))+b
    def reg(name,v):
        return pkt(0,struct.pack("<II",len(name),len(v))+name+struct.pack("<%dI"%len(v),*v))
    p=D/(name+".kmb")
    p.write_bytes(bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")+struct.pack("<4I",2,7,46,2)+struct.pack("<9Q",len(ops),len(a[2]),len(a[5]),len(a[7]),len(a[8]),len(a[9]),0,0,0)+reg(b"Q",[(1<<31)|j for j in range(7)])+reg(b"B",list(range(46)))+pkt(1,ops)+b"".join(pkt(t,struct.pack("<%dI"%len(a[t]),*a[t])) for t in range(2,10))+pkt(10,b"")+pkt(11,struct.pack("<Q",0)))
    return p
off=0;receipt=[]
for k in range(6):
    n,m,*flags=struct.unpack_from("<HH8H",raw,off);off+=20
    old=emit(raw[off:off+6*n],n,f"old{k}");off+=6*n
    new=emit(raw[off:off+6*m],m,f"new{k}");off+=6*m
    c,d=[km.Circuit.from_file(str(p)) for p in (old,new)]
    assert c.num_qubits==d.num_qubits==7
    assert int(c.operation_statistics().num_toffoli_like)==9
    assert int(d.operation_statistics().num_toffoli_like)==3
    Q=km.array([km.q(i) for i in range(7)])
    B=km.array([km.b(i) for i in range(46)])
    for f in flags:
        X=((np.arange(128,dtype=np.uint16)[None,:]>>np.arange(7,dtype=np.uint16)[:,None])&1).astype(bool)
        Y=np.repeat((((f>>np.arange(46,dtype=np.int64))&1)!=0)[:,None],128,axis=1)
        outs=[]
        for circ in (c,d):
            sim=km.Simulator(batch_size=128,seed=20261129,debug_print=False,counting_operations=True)
            sim.use_same_registers_as(circ);sim.write_across_shots(Q,X);sim.write_across_shots(B,Y);sim.do(circ)
            outs.append((sim.read_across_shots(Q),sim.read_across_shots(B),sim.read_phase_flipped_across_shots(),int(sim.operation_statistics().num_toffoli_like)))
        assert all(np.array_equal(a,b) for a,b in zip(outs[0][:3],outs[1][:3])),(k,f)
        assert outs[1][3]<=outs[0][3]
    r=dict(block=k,old_static=9,new_static=3,cases=1024,errors=0,old_sha256=hashlib.sha256(old.read_bytes()).hexdigest(),new_sha256=hashlib.sha256(new.read_bytes()).hexdigest())
    receipt.append(r);print(json.dumps(r),flush=True)
assert off==len(raw)
(D/"native_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
