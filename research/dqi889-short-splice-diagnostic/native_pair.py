"""Fixed-seed stock KickMix ABI probe; not the official two-salt campaign."""
import gc, hashlib, json, sys
from pathlib import Path
import kickmix as km
import numpy as np
import verify_submission_dqi as official

spec=official.ProblemSpecDQI.benchmark_instance()
parts=np.random.SeedSequence(678,pool_size=8).generate_state(8,dtype=np.uint64)
seed=int.from_bytes(parts[4:],'little')
sy,mask,truth=official.sample_shots(spec,official.FieldTables(km.GF2Field(spec.degree)),
                                    np.random.default_rng(int.from_bytes(parts[:4],'little')),256)
si=official.to_bits(sy,12)
mi=official.to_bits(mask,12)

def batch(path):
    with path.open('rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
    c=km.Circuit.from_file(str(path),format='kmb')
    sq,mb,aq=official.validate_registers(c,spec)
    sq,mb=km.array(sq),km.array(mb)
    sim=km.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(c)
    sim.write_across_shots(sq,si)
    sim.write_across_shots(mb,mi)
    sim.do(c)
    cnt=lambda a:int(np.count_nonzero(a))
    ph=sim.read_phase_flipped_across_shots()
    return dict(raw_sha256=sha,qubits=c.num_qubits,ops=len(c),shots=256,
                mean_paid=sim.operation_statistics().num_toffoli_like/256,
                syndrome=cnt((sim.read_across_shots(sq)^si).any(axis=0)),
                mask=cnt((sim.read_across_shots(mb)^mi).any(axis=0)),
                ancilla=cnt(sim.read_across_shots(aq).any(axis=0)),
                phase_mismatch=cnt(ph^truth),phase_packed=np.packbits(ph,bitorder='little').tobytes().hex())

for p in sys.argv[1:]:
    r=batch(Path(p));gc.collect();print(json.dumps(r),flush=True)
