import sys, hashlib, json
sys.path.insert(0,'/tmp/rawwork/frac/work/restart/source/runtime')
import verify_submission_dqi as v
import kickmix as km
import numpy as np
p='/tmp/rawwork/direct.kmb'
with open(p,'rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()=='6a4378cde283da6a37f75f31250b0037d81bbbf4ba30229334a09e6547238801'
c=km.Circuit.from_file(p,format='kmb')
print('Loaded kernel',c.num_qubits,c.num_bits,len(c),flush=True)
spec=v.ProblemSpecDQI.benchmark_instance(num_shots=144)
tables=v.FieldTables(km.GF2Field(12))
rng=np.random.default_rng(420791)
groups=[]
for weight in range(36):
    w=np.zeros(36);w[weight]=1
    groups.append(v.sample_shots(spec,tables,rng,4,w))
syndromes,mbuc,phases=tuple(np.concatenate([g[k] for g in groups],axis=0) for k in range(3))
sreg,breg,areg=v.validate_registers(c,spec)
sreg,breg=km.array(sreg),km.array(breg)
sbits=v.to_bits(syndromes,12);bbits=v.to_bits(mbuc,12)
for seed in [42,314159,987654321]:
    sim=km.Simulator(batch_size=144,debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(c)
    sim.write_across_shots(sreg,sbits)
    sim.write_across_shots(breg,bbits)
    sim.do(c)
    syn=(sim.read_across_shots(sreg)!=sbits).any(axis=0)
    anc=sim.read_across_shots(areg).any(axis=0)
    mask=(sim.read_across_shots(breg)!=bbits).any(axis=0)
    phase=(sim.read_phase_flipped_across_shots()!=phases)
    print(json.dumps({'seed':seed,'shots':144,'weights':list(range(36)), 'syndrome_errors':int(syn.sum()),'ancilla_errors':int(anc.sum()),'mask_errors':int(mask.sum()),'phase_errors':int(phase.sum()),'failed_weights':sorted(set((np.flatnonzero(syn|anc|mask|phase)//4).tolist())), 'mean_paid':int(sim.operation_statistics().num_toffoli_like)/144}),flush=True)
