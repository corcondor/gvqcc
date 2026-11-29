"""Cross-check the portable full evaluator with native KickMix on a named-register tape."""
import hashlib,io,json,struct,subprocess
from pathlib import Path
import numpy as np
import kickmix as km
from replay_full_portable import build,WORK
from sparse_guard import serialize
ROOT=Path(__file__).resolve().parent

def main():
    exe=build();g=[(129,(),0,0),(49,(0,1,878),0,0),(33,(878,2),0,0),
        (80,(878,),49140,0),(160,(0,1),0,49140),(64,(),49140,0),
        (48,(3,4,5),0,0),(1,(),0,0),(17,(899,),0,0),(17,(899,),0,0)]
    raw=serialize(g,900,49141);head=bytearray(raw[:104]);struct.pack_into('<I',head,28,4165)
    regs=bytearray()
    for name,count,quantum in [('S',70,True),('E',4095,False)]:
        for j in range(count):
            label=(name+str(j)).encode();p=struct.pack('<II',len(label),12)+label
            p+=b''.join(struct.pack('<I',12*j+k+(0x80000000 if quantum else 0)) for k in range(12))
            regs+=struct.pack('<QQ',0,len(p))+p
    raw=bytes(head)+regs+raw[104:];c=km.Circuit.from_file(io.BytesIO(raw),format='kmb')
    n=128;rng=np.random.default_rng(20261130)
    q=np.zeros((900,n),bool);q[:840]=rng.integers(0,2,(840,n),dtype=np.uint8)
    b=np.zeros((49141,n),bool);b[:49140]=rng.integers(0,2,(49140,n),dtype=np.uint8)
    want=q.copy();want[2]^=q[0]&q[1]&b[0];phase=q[3]&q[4]&q[5]&b[0]
    def packed(x):
        padded=np.zeros((len(x),512),np.uint8);padded[:,:n]=x
        return np.packbits(padded,axis=1,bitorder='little').tobytes()
    panel=struct.pack('<IIIQ',1,0,n,391)+packed(q[:840])+packed(b[:49140])+packed(phase[None,:])
    panel_path=WORK/'synthetic.bin';panel_path.write_bytes(panel);result=WORK/'synthetic.out'
    proc=subprocess.run([str(exe),'-',str(panel_path),str(result)],input=struct.pack('<Q',len(raw))+raw,
                        capture_output=True,check=True)
    data=result.read_bytes();assert struct.unpack_from('<II',data)==(1,n)
    paid=struct.unpack_from('<Q',data,8)[0];assert paid==2*int(b[0].sum())
    assert data[16:80]==packed(phase[None,:]) and data[80:]==packed(want[:840])
    sim=km.Simulator(batch_size=n,seed=391,counting_operations=True);sim.use_same_registers_as(c)
    qs=km.array([km.q(i) for i in range(900)]);bs=km.array([km.b(i) for i in range(49141)])
    sim.write_across_shots(qs,q);sim.write_across_shots(bs,b);sim.do(c)
    assert np.array_equal(sim.read_across_shots(qs),want)
    assert np.array_equal(sim.read_across_shots(bs),b)
    assert np.array_equal(sim.read_phase_flipped_across_shots(),phase)
    assert int(sim.operation_statistics().num_toffoli_like)==paid
    receipt=dict(scope='Portable C++ evaluator versus native KickMix on synthetic named-register tape',
        shots=n,qubits=900,bits=49141,errors=0,hmr_debt_repaid=True,paid=paid,
        kmb_sha256=hashlib.sha256(raw).hexdigest(),full_decoder_native_sdk_claim=False)
    (ROOT/'portable_evaluator_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt)
if __name__=='__main__':main()
