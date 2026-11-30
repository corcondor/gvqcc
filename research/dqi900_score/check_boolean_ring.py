"""Exhaustive Native regressions for nonlinear-witness substitutions.

This exercises actual emitted fixture KMBs, including dirty inputs, XOR
cancellation, repeated variables, negative classical guards and latched scopes.
It proves no claim about the complete DQI decoder or finite-field algorithms.
"""
from pathlib import Path
import io,json,struct,subprocess,sys
import numpy as np
import kickmix as km

def write(path,gates):
    # KickMix requires both declared maxima to occur in the instruction stream.
    # These identity pairs preserve private and public register contents.
    gates=gates+[(33,899,898,0,0,0)]*2+[(66,0,0,0,1,0)]*2
    arrays={i:[] for i in range(2,10)};ops=[]
    for op,a,b,t,bit,cond in gates:
        ops.append(op);arity=(op&48)>>4
        if arity==3:arrays[2].append(a);arrays[3].append(b);arrays[4].append(t)
        elif arity==2:arrays[5].append(a);arrays[6].append(b)
        elif arity==1:arrays[7].append(a)
        if op&64:arrays[8].append(bit)
        if op&128:arrays[9].append(cond)
    def packet(tag,data):return struct.pack('<QQ',tag,len(data))+data
    counts=[len(ops),len(arrays[2]),len(arrays[5]),len(arrays[7]),len(arrays[8]),len(arrays[9]),0,0,0]
    raw=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')+struct.pack('<4I9Q',2,900,2,2,*counts)
    for name,ids in [('S',[(1<<31)|i for i in range(8)]),('E',[0,1])]:
        raw+=packet(0,struct.pack('<II',len(name),len(ids))+name.encode()+struct.pack('<'+'I'*len(ids),*ids))
    raw+=packet(1,bytes(ops))
    for i in range(2,10):raw+=packet(i,struct.pack('<'+'I'*len(arrays[i]),*arrays[i]))
    raw+=packet(10,b'')+packet(11,struct.pack('<Q',0));path.write_bytes(raw)

def g(op,a=0,b=0,t=0,bit=0,cond=0):return op,a,b,t,bit,cond

cases={
 'expanded_product':[g(49,0,1,840),g(33,1,0),g(49,0,1,841)],
 'clifford_phase':[g(49,0,1,840),g(48,0,1,840)],
 'complement_product':[g(49,0,1,840),g(33,840,841),g(17,841),g(49,840,841,842)],
 'conditional_witness':[g(145,840,cond=0),g(145,841,cond=1),g(33,840,841),g(145,842,cond=0),g(145,843,cond=1),g(33,842,843),g(49,841,843,844)],
 'classical_complement':[g(66,bit=0),g(145,840,cond=0),g(66,bit=0),g(145,841,cond=1),g(49,840,841,842),g(48,840,841,842)],
 'latched_guard':[g(129,cond=0),g(66,bit=0),g(49,0,1,840),g(33,1,0),g(49,0,1,841),g(1)],
 'product_uncompute':[g(49,0,1,840),g(49,0,1,840)],
 'conditional_uncompute':[g(49,0,1,840),g(177,0,1,840,cond=0),g(80,840,bit=0),g(160,0,1,cond=0),g(64,bit=0)],
 'guarded_live_product':[g(49,0,1,840),g(177,0,1,841,cond=0)],
 'guarded_live_phase':[g(49,0,1,840),g(176,0,1,840,cond=0)],
}

def replay(path):
    n=1024;c=km.Circuit.from_file(io.BytesIO(path.read_bytes()),format='kmb')
    sim=km.Simulator(batch_size=n,seed=2026113011,counting_operations=True,debug_print=False);sim.use_same_registers_as(c)
    values=((np.arange(n)[None,:]>>np.arange(10)[:,None])&1).astype(bool)
    sim.write_across_shots(km.array([km.q(i) for i in range(8)]),values[:8]);sim.write_across_shots(km.array([km.b(i) for i in range(2)]),values[8:]);sim.do(c)
    B=struct.unpack_from('<I',path.read_bytes(),24)[0]
    if B>2:assert not sim.read_across_shots(km.array([km.b(i) for i in range(2,B)])).any()
    return sim.read_across_shots(km.array([km.q(i) for i in range(900)])),sim.read_phase_flipped_across_shots(),sim.read_across_shots(km.array([km.b(i) for i in range(2)]))

def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True);rows=[]
    for name,gates in cases.items():
        src=out/(name+'.kmb');dst=out/(name+'.new.kmb');ref=out/(name+'.reference.kmb');p=out/(name+'.patches');write(src,gates)
        subprocess.run([str(out.parent/'opt'),str(src),str(p),'--fixture'],check=True)
        subprocess.run([str(out.parent/'apply'),str(src),str(p)+'.bin',str(dst),str(ref)],check=True)
        before=replay(ref);after=replay(dst)
        assert all(np.array_equal(a,b) for a,b in zip(before,after)),name
        result=json.loads(p.with_suffix('.patches.json').read_text());rows.append(dict(name=name,shots=1024,**result))
    assert rows[0]['static_paid_delta']<0 and rows[1]['static_paid_delta']<0
    result=dict(scope='exhaustive synthetic Boolean substitutions, not full DQI',shots=len(rows)*1024,cases=rows,errors=0)
    (out.parent/'boolean_ring_regression.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))

if __name__=='__main__':main()
