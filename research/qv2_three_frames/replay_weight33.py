import sys, json, gc
from pathlib import Path
import numpy as np
import kickmix as km
if len(sys.argv) != 5:
    raise SystemExit("usage: failed_batch.py OFFICIAL_VERIFIER_DIRECTORY PR670.kmb CANDIDATE.kmb REPORT.json")
sys.path.insert(0, sys.argv[1])
import verify_submission_dqi as v
parent='a833f89f27c38eebb10dd92d90e44419188727fc564b41e0462d5e17ce3cd4ec'
start=7424; n=256; i=start//n
spec=v.ProblemSpecDQI.benchmark_instance()
seeds=np.random.SeedSequence(v._initial_seed(parent,'notebook-verification'),pool_size=8).generate_state(8*400,dtype=np.uint64).reshape(-1,2,4)
rs,ms=[int.from_bytes(s,'little') for s in seeds[i]]
wp=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
weights=np.random.default_rng(rs).choice(len(wp),size=n,p=wp)
sy,mb,expected_phase=v.sample_shots(spec,v.FieldTables(km.GF2Field(spec.degree)),np.random.default_rng(rs),n,wp)
rng=np.random.default_rng(rs)
w2=rng.choice(len(wp),size=n,p=wp);m2=rng.integers(0,4095,size=(n,4095),endpoint=True,dtype=np.int64)
assert np.array_equal(mb,m2) and np.array_equal(weights,w2)
witness={}
for j in range(20):
    if w2[j]:
        indices=rng.choice(4095,size=w2[j],replace=False)
        values=rng.integers(1,4095,size=w2[j],endpoint=True,dtype=np.int64)
        if j==19:
            table=v.FieldTables(km.GF2Field(spec.degree)); sy2=np.bitwise_xor.reduce(table.antilog[(table.log[values][None,:]+np.arange(1,71)[:,None]*indices)%4095],axis=1)
            assert np.array_equal(sy2,sy[j])
            witness=dict(positions=list(map(int,indices)),values=list(map(int,values)),input_syndrome=list(map(int,sy[j])),expected_phase_flipped=bool(expected_phase[j]),public_mask_uint16_le_hex=mb[j].astype('<u2').tobytes().hex())
out=[]
for fn in sys.argv[2:4]:
 c=km.Circuit.from_file(fn,format='kmb')
 sq,eb,aux=v.validate_registers(c,spec); s=km.array(sq);e=km.array(eb)
 sim=km.Simulator(batch_size=n,seed=ms,counting_operations=True)
 sim.use_same_registers_as(c); qs=v.to_bits(sy,spec.degree);bits=v.to_bits(mb,spec.degree)
 sim.write_across_shots(s,qs);sim.write_across_shots(e,bits);sim.do(c)
 sbits=sim.read_across_shots(s); svals=(sbits[:,19].reshape(70,12).astype(int)@(1<<np.arange(12))).tolist();val=(sbits!=qs).any(axis=0); wk=sim.read_across_shots(aux).any(axis=0); ph=sim.read_phase_flipped_across_shots()!=expected_phase
 mask=(sim.read_across_shots(e)!=bits).any(axis=0)
 shots=[dict(actual_syndrome=svals,actual_phase_flipped=bool(sim.read_phase_flipped_across_shots()[j]),quantum_bit_differences=np.flatnonzero(sbits[:,j]!=qs[:,j]).tolist(),shot_in_batch=int(j),shot_zero_based=int(j)+start,weight=int(weights[j]),value_error=bool(val[j]),workspace_error=bool(wk[j]),raw_phase_error=bool(ph[j]),public_mask_error=bool(mask[j])) for j in np.where(val|wk|ph|mask)[0]]
 out.append(dict(circuit=Path(fn).name,paid=sim.operation_statistics().num_toffoli_like,errors=shots))
 del sim,c;gc.collect()
Path(sys.argv[4]).write_text(json.dumps(dict(parent_hash=parent,salt='notebook-verification',start=start,shots=n,input_seed=rs,measurement_seed=ms,input=witness,pair=out),indent=2)+'\n')
