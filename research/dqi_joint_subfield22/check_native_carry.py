"""Native KickMix serialization test of the precise classical carry rewrite.
Not a full 900Q replay or an official score test."""
import struct
from pathlib import Path
import numpy as np
import kickmix as km

def packet(k, data):
    return struct.pack("<QQ",k,len(data))+data

def encode(template, gates):
    h=list(struct.unpack_from("<4I9Q",template,16))
    cols={i:bytearray() for i in range(1,10)}
    for op,wire,bit,cond in gates:
        cols[1].append(op)
        if wire is not None: cols[7]+=struct.pack("<I",wire)
        if bit is not None: cols[8]+=struct.pack("<I",bit)
        if cond is not None: cols[9]+=struct.pack("<I",cond)
    h[4]=len(cols[1]);h[5]=h[6]=0
    h[7]=len(cols[7])//4;h[8]=len(cols[8])//4;h[9]=len(cols[9])//4
    out=bytearray(template[:16]+struct.pack("<4I9Q",*h))
    off=104
    while off<len(template):
        k,n=struct.unpack_from("<QQ",template,off);off+=16
        data=template[off:off+n];off+=n
        out+=packet(k,cols[k] if k in cols else data)
    return bytes(out)

def make_template():
    cb=km.CircuitBuilder();cb.set_max_qubits(1)
    q=list(cb.create_quantum_register(1,"Q"))
    b=list(cb.create_classical_register(13,"B"))
    cb.x(q[0]);cb.x(q[0]);cb.bit_store(b[12],False)
    cb.finish_circuit().to_file("seed.kmb",format="kmb")
    return Path("seed.kmb").read_bytes()

def gates(new):
    g=[(17,0,None,None),(17,0,None,None)]
    def put(op,bit=None,cond=None):g.append((op,None,bit,cond))
    if new:
        put(65,12)
        for i in range(12):
            put(194,i,12);put(192,12,i)
    else:
        for i in range(11):put(129,cond=i)
        put(66,11)
        for i in reversed(range(11)):
            put(1);put(66,i)
    put(64,12)
    return g

def main():
    template=make_template(); circuits=[]
    for name,new in [("old",False),("new",True)]:
        fn=f"{name}.kmb";Path(fn).write_bytes(encode(template,gates(new)))
        c=km.Circuit.from_file(fn)
        assert int(c.operation_statistics().num_toffoli_like)==0
        circuits.append(c)
    for start in range(0,4096,128):
        v=np.arange(start,start+128,dtype=np.int64)
        b=np.zeros((13,128),dtype=bool)
        b[:12]=((v[None,:]>>np.arange(12)[:,None])&1).astype(bool)
        expected=np.zeros_like(b)
        expected[:12]=((((v+1)%4096)[None,:]>>np.arange(12)[:,None])&1).astype(bool)
        results=[]
        for c in circuits:
            s=km.Simulator(batch_size=128,seed=20261129,debug_print=False,counting_operations=True)
            s.use_same_registers_as(c);s.write_across_shots("Q",np.zeros((1,128),dtype=bool));s.write_across_shots("B",b);s.do(c)
            got=s.read_across_shots("B")
            assert np.array_equal(got,expected)
            assert not np.any(s.read_across_shots("Q"))
            assert not np.any(s.read_phase_flipped_across_shots())
            assert int(s.operation_statistics().num_toffoli_like)==0
            results.append(got)
        assert np.array_equal(*results)
    print("native KickMix: all 4096 12-bit inputs, both circuits, identical increments and zero phase/paid")

if __name__=="__main__":main()
