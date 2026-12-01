"""Native KickMix module verification; no competition data or submission."""
import json
from pathlib import Path
import numpy as np
import kickmix as km
import phase4 as P
import native_trace4 as N

def main():
    b=km.CircuitBuilder()
    n=b.create_quantum_register(6,'n')
    m=b.create_classical_register(6,'mask')
    N.emit_phase(b,km,n,m)
    c=b.finish_circuit()
    assert c.operation_statistics().num_toffoli_like==4
    assert c.num_qubits==10
    c.to_file('trace4_native.kmx',format='kmx')
    c.to_file('trace4_native.kmb',format='kmb')
    c=km.Circuit.from_file('trace4_native.kmb',format='kmb')
    xs=np.array([i%64 for i in range(4096)],dtype=np.uint64)
    ms=np.array([i//64 for i in range(4096)],dtype=np.uint64)
    qv=((xs[None,:]>>np.arange(6,dtype=np.uint64)[:,None])&1).astype(bool)
    mv=((ms[None,:]>>np.arange(6,dtype=np.uint64)[:,None])&1).astype(bool)
    want=np.array([P.parity(int(t)&P.INV[int(x)]) for x,t in zip(xs,ms)],dtype=bool)
    reports=[]
    for seed in (501508,506509):
        sim=km.Simulator(batch_size=4096,debug_print=False,counting_operations=True,seed=seed)
        sim.use_same_registers_as(c)
        sim.write_across_shots(n,qv);sim.write_across_shots(m,mv);sim.do(c)
        assert np.array_equal(sim.read_across_shots(n),qv)
        assert np.array_equal(sim.read_across_shots(m),mv)
        assert not sim.read_across_shots(km.array([km.q(i) for i in range(6,10)])).any()
        assert np.array_equal(sim.read_phase_flipped_across_shots(),want)
        paid=sim.operation_statistics().num_toffoli_like
        assert paid==16128,(paid,4096)
        reports.append(dict(seed=seed,checks=4096,paid=paid/4096,errors=0,static_paid=4,width=c.num_qubits))
    Path('trace4_native_receipt.json').write_text(json.dumps(reports,indent=2))
    print(json.dumps(reports,indent=2))
if __name__=='__main__':main()
