"""Native zero-paid conditional pad phase repayment with a supplied quantum flag.
NOT coherent rank computation or a complete DQI circuit."""
from pathlib import Path
import json
import numpy as np
import kickmix as km
b=km.CircuitBuilder(); b.set_max_qubits(841)
s=list(b.create_quantum_register(840,'S'));f=list(b.create_quantum_register(1,'flag'))[0];m=list(b.create_classical_register(1,'m'))[0]
for j in range(70):b.cx(f,s[12*j])
b.cz(m,f)
for j in range(70):b.cx(f,s[12*j])
c=b.finish_circuit();assert c.num_qubits==841
assert int(c.operation_statistics().num_toffoli_like)==0
p=Path(__file__).with_name('conditional_pad_roundtrip.kmb');c.to_file(str(p),format='kmb');c=km.Circuit.from_file(str(p))
r=np.random.default_rng(34671);rows=2048;a=r.integers(0,2,size=(841,rows),dtype=np.uint8).astype(bool);z=r.integers(0,2,size=(1,rows),dtype=np.uint8).astype(bool)
for seed in (17,97):
 sim=km.Simulator(batch_size=rows,seed=seed,debug_print=False,counting_operations=True);sim.use_same_registers_as(c)
 qs=km.array([km.q(j) for j in range(841)]);cs=km.array([km.b(0)])
 sim.write_across_shots(qs,a);sim.write_across_shots(cs,z);sim.do(c)
 assert np.array_equal(sim.read_across_shots(qs),a)
 assert np.array_equal(sim.read_across_shots(cs),z)
 assert np.array_equal(sim.read_phase_flipped_across_shots(),a[-1]&z[0])
print(json.dumps(dict(Q=c.num_qubits,paid=int(c.operation_statistics().num_toffoli_like),ops=len(c),shots=4096,errors=0)))
