"""Stock KickMix diagnostic on the first batch of each candidate salt.
A 256-shot spot check per salt is not the official 102,400-shot run.
"""
import hashlib
import json
import sys
from pathlib import Path
import kickmix as km
import numpy as np
import verify_submission_dqi as official

p=Path(sys.argv[1])
with p.open("rb") as rd: pin=hashlib.file_digest(rd,"sha256").hexdigest()
c=km.Circuit.from_file(str(p),format="kmb")
spec=official.ProblemSpecDQI.benchmark_instance()
qs, bs, anc=official.validate_registers(c,spec)
qs=km.array(qs);bs=km.array(bs)
field=official.FieldTables(km.GF2Field(spec.degree))
for salt in ("","notebook-verification"):
    initial=official._initial_seed(pin,salt)
    seeds=np.random.SeedSequence(initial,pool_size=8).generate_state(3200,dtype=np.uint64).reshape(400,2,4)[0]
    gen,measure=(int.from_bytes(s,"little") for s in seeds)
    s,m,p=official.sample_shots(spec,field,np.random.default_rng(gen),256)
    q0=official.to_bits(s,12);b0=official.to_bits(m,12)
    sim=km.Simulator(batch_size=256,counting_operations=True,seed=measure,debug_print=False)
    sim.use_same_registers_as(c);sim.write_across_shots(qs,q0);sim.write_across_shots(bs,b0);sim.do(c)
    val=(sim.read_across_shots(qs)!=q0).any(axis=0)
    anc_bad=sim.read_across_shots(anc).any(axis=0)
    mask=(sim.read_across_shots(bs)!=b0).any(axis=0)
    phase=sim.read_phase_flipped_across_shots()!=p
    print(json.dumps(dict(raw_sha256=pin,salt=salt or "default",shots=256,qubits=c.num_qubits,
              mean_paid=sim.operation_statistics().num_toffoli_like/256,
              syndrome=int(val.sum()),ancilla=int(anc_bad.sum()),mask=int(mask.sum()),
              phase=int((phase&~(val|anc_bad)).sum()))),flush=True)
