'''Diagnostic using unmodified, SHA-pinned official distribution and native runtime.
This is not the official verifier's full run. Uses file hash for seed instead
of reserializing the huge circuit, and omits reaction_depth. No scoring claim.'''
import hashlib,json,sys,time
from pathlib import Path
import numpy as np
import kickmix as km
from importlib.metadata import version
sys.path.insert(0,str(Path(__file__).resolve().parent/'verifier'))
import verify_submission_dqi as v
assert hashlib.sha256(Path(v.__file__).read_bytes()).hexdigest()=='f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'
path=Path(sys.argv[1]); N=int(sys.argv[2]) if len(sys.argv)>2 else 2048
assert N%256==0
with path.open('rb') as f: digest=hashlib.file_digest(f,'sha256').hexdigest()
salt='general895-v14-diagnostic-20261202'
spec=v.ProblemSpecDQI.benchmark_instance(num_shots=N)
c=km.Circuit.from_file(str(path),format='kmb');stats=c.operation_statistics();assert 'Z_POW' not in stats
sq,mb,anc=v.validate_registers(c,spec);sq=km.array(sq);mb=km.array(mb)
tables=v.FieldTables(km.GF2Field(spec.degree)); probs=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
seeds=np.random.SeedSequence(v._initial_seed(digest,salt),pool_size=8).generate_state(8*(N//256),dtype=np.uint64).reshape(-1,2,4)
err_v=err_p=paid=0;start=time.monotonic()
for i in range(N//256):
    rng=np.random.default_rng(int.from_bytes(seeds[i,0],'little'))
    sy,mask,phase=v.sample_shots(spec,tables,rng,256,probs)
    s=km.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=int.from_bytes(seeds[i,1],'little'));s.use_same_registers_as(c)
    ib=v.to_bits(sy,spec.degree);s.write_across_shots(sq,ib);s.write_across_shots(mb,v.to_bits(mask,spec.degree));s.do(c)
    bad=(s.read_across_shots(sq)^ib).any(axis=0)|s.read_across_shots(anc).any(axis=0)
    pbad=(s.read_phase_flipped_across_shots()^phase)&~bad
    err_v+=int(bad.sum());err_p+=int(pbad.sum());paid+=int(s.operation_statistics().num_toffoli_like)
    del s
    print(f'{256*(i+1)}/{N} value_errors={err_v} phase_errors={err_p}',file=sys.stderr,flush=True)
result=dict(status='DIAGNOSTIC_ONLY',shots=N,value_errors=err_v,phase_errors=err_p,mean_paid=paid/N,paid_total=paid,qubits=c.num_qubits,circuit_file_sha256=digest,verifier_sha256=hashlib.sha256(Path(v.__file__).read_bytes()).hexdigest(),kickmix=version('kickmix'),numpy=np.__version__,salt=salt,seed_convention='raw file SHA256; canonical reserialization not checked',canonical_serialization_verified=False,reaction_depth_evaluated=False,seconds=time.monotonic()-start)
print(json.dumps(result,indent=2),flush=True)
