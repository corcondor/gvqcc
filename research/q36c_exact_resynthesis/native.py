# Exact donor native KickMix matched-input diagnostic; not official score.
import hashlib,json,sys,gc
from pathlib import Path
import numpy as np
import kickmix as km
from importlib.metadata import version
sys.path.insert(0,'work/verifier')
import verify_submission_dqi as v
assert version('kickmix')=='1.0.0'
assert hashlib.sha256(Path(v.__file__).read_bytes()).hexdigest()=='f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'
base=Path('work/dqi.kmb');new=Path('work/resynth.kmb');N=2048
assert hashlib.file_digest(base.open('rb'),'sha256').hexdigest()=='3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
spec=v.ProblemSpecDQI.benchmark_instance(num_shots=N);tables=v.FieldTables(km.GF2Field(spec.degree));probs=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
seeds=np.random.SeedSequence(2026120203).generate_state(2*(N//256),dtype=np.uint64).reshape(-1,2)
def run(path):
 c=km.Circuit.from_file(str(path),format='kmb');sq,mb,anc=v.validate_registers(c,spec);sq=km.array(sq);mb=km.array(mb);rows=[];out=[]
 for i,(a,b) in enumerate(seeds):
  p=probs if i<4 else (np.full(spec.max_errors+1,1/(spec.max_errors+1)) if i<6 else np.eye(spec.max_errors+1)[-1]);sy,m,ph=v.sample_shots(spec,tables,np.random.default_rng(int(a)),256,p)
  s=km.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=int(b));s.use_same_registers_as(c);ib=v.to_bits(sy,spec.degree);s.write_across_shots(sq,ib);s.write_across_shots(mb,v.to_bits(m,spec.degree));s.do(c);rv=s.read_across_shots(sq);ra=s.read_across_shots(anc);rp=s.read_phase_flipped_across_shots();bad=(rv^ib).any(axis=0)|ra.any(axis=0);pb=(rp^ph)&~bad
  rows.append(dict(batch=i,paid=int(s.operation_statistics().num_toffoli_like),value_errors=int(bad.sum()),phase_errors=int(pb.sum())))
  out.append((rv.copy(),ra.copy(),rp.copy(),s.read_across_shots(mb).copy()));del s
  print(path.name,i,rows[-1],file=sys.stderr,flush=True)
 del c;gc.collect();return dict(sha256=hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),shots=N,mean_paid=sum(r['paid'] for r in rows)/N,value_errors=sum(r['value_errors'] for r in rows),phase_errors=sum(r['phase_errors'] for r in rows),batches=rows),out
p,a=run(base);q,b=run(new);d=[]
for t,u in zip(a,b):d.append(int(np.count_nonzero((t[0]^u[0]).any(axis=0)|(t[1]^u[1]).any(axis=0)|(t[2]^u[2])|(t[3]^u[3]).any(axis=0))))
r=dict(status='DIAGNOSTIC_ONLY',runtime=version('kickmix'),base=p,candidate=q,mean_saving=p['mean_paid']-q['mean_paid'],output_mismatch_counts=d,output_mismatches=sum(d))
print(json.dumps(r,indent=2));Path('work/native.json').write_text(json.dumps(r,indent=2));assert not sum(d)
