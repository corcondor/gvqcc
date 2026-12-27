# SPDX-License-Identifier: Apache-2.0
import importlib.metadata,json
from pathlib import Path
import numpy as np
import kickmix as km
from adapter import inverse_xor,mul
from gf64_restricted import emit_inverse_xor
def bits(v,n):
    return ((np.asarray(v,dtype=np.uint64)[None,:]>>np.arange(n,dtype=np.uint64)[:,None])&1).astype(bool)
inv=[0]+[next(b for b in range(1,64) if mul(a,b)==1) for a in range(1,64)]
def test(label,emitter,paid,width):
    b=km.CircuitBuilder();s=b.create_quantum_register(6,'source');t=b.create_quantum_register(6,'dirty_targets')
    emitter(b,s,t,km);c=b.finish_circuit()
    c.to_file(label+'.kmb',format='kmb');c=km.Circuit.from_file(label+'.kmb',format='kmb')
    assert c.num_qubits==width and c.operation_statistics().num_toffoli_like==paid
    results=[]
    for seed in [20261208,20261209]:
        total=0
        for start in range(0,4096,256):
            xs=[i%64 for i in range(start,start+256)];ts=[i//64 for i in range(start,start+256)]
            sim=km.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=seed+start)
            sim.use_same_registers_as(c)
            sim.write_across_shots(s,bits(xs,6));sim.write_across_shots(t,bits(ts,6));sim.do(c)
            assert np.array_equal(sim.read_across_shots(s),bits(xs,6))
            assert np.array_equal(sim.read_across_shots(t),bits([v^inv[x] for x,v in zip(xs,ts)],6))
            assert not sim.read_across_shots(km.array([km.q(i) for i in range(c.num_qubits)]))[12:].any()
            assert not sim.read_phase_flipped_across_shots().any()
            total+=sim.operation_statistics().num_toffoli_like
        assert total==4096*paid
        results.append(dict(seed=seed,checks=4096,mean_paid=total/4096,errors=0))
    return dict(width=width,static_paid=paid,panels=results)
if __name__=='__main__':
    assert importlib.metadata.version('kickmix')=='1.0.0'
    r={'parent':test('inverse18_parent',emit_inverse_xor,19,18),'candidate':test('inverse17_temporal',inverse_xor,20,17),'scope':'local; not raw-S DQI'}
    print(json.dumps(r,indent=2));Path('native_receipt.json').write_text(json.dumps(r,indent=2)+'\n')
