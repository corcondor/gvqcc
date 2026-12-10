import sys, json, hashlib, time
from pathlib import Path
import numpy as np
import kickmix as km
sys.path.insert(0,str(Path(__file__).parent/"runtime"))
import verify_submission_dqi as v
path=Path("/tmp/dqi/standalone.kmb")
sha=hashlib.file_digest(path.open("rb"),"sha256").hexdigest()
print("CIRCUIT",sha,flush=True)
c=km.Circuit.from_file(str(path),format="kmb")
spec=v.ProblemSpecDQI.benchmark_instance(num_shots=256)
q,b,a=v.validate_registers(c,spec)
q,b=km.array(q),km.array(b)
tables=v.FieldTables(km.GF2Field(12))
def execute(label,S,M,T,seed):
    sim=km.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(c)
    s0=v.to_bits(S,12); m0=v.to_bits(M,12)
    sim.write_across_shots(q,s0);sim.write_across_shots(b,m0)
    t=time.monotonic();sim.do(c)
    r=dict(panel=label,shots=256,syndrome=int((sim.read_across_shots(q)^s0).any(axis=0).sum()),ancilla=int(sim.read_across_shots(a).any(axis=0).sum()),mask=int((sim.read_across_shots(b)^m0).any(axis=0).sum()),phase=int((sim.read_phase_flipped_across_shots()^T).sum()),paid=int(sim.operation_statistics().num_toffoli_like)/256,seconds=time.monotonic()-t)
    print(json.dumps(r),flush=True);return r
results=[]
for salt in ("","notebook-verification"):
    seeds=np.random.SeedSequence(v._initial_seed(sha,salt),pool_size=8).generate_state(8,dtype=np.uint64).reshape(-1,2,4)
    S,M,T=v.sample_shots(spec,tables,np.random.default_rng(int.from_bytes(seeds[0,0],"little")),256)
    results.append(execute(salt or "default",S,M,T,int.from_bytes(seeds[0,1],"little")))
# independent uniform balanced weights, no official labels used in gate synthesis
rng=np.random.default_rng(202612110525)
M=rng.integers(0,4096,size=(256,4095),dtype=np.int64);S=np.zeros((256,70),dtype=np.int64);T=np.zeros(256,dtype=bool)
for i in range(256):
    w=i%36
    if not w:continue
    p=rng.choice(4095,size=w,replace=False);e=rng.integers(1,4096,size=w)
    S[i]=np.bitwise_xor.reduce(tables.antilog[(tables.log[e][None,:]+np.arange(1,71)[:,None]*p[None,:])%4095],axis=1)
    T[i]=sum(int(x).bit_count() for x in e&M[i,p])%2
results.append(execute("independent-balanced",S,M,T,202612110525))
Path("/tmp/dqi/standalone_receipt.json").write_text(json.dumps(dict(sha256=sha,results=results,scope="first 256 per salt plus balanced independent 256; not full official evaluation"),indent=2))
