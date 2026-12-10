import os,sys,json,hashlib,gc,subprocess
from pathlib import Path
import kickmix as km,numpy as np
sys.path.insert(0,'/tmp/redo/source/work/restart/source/runtime')
import verify_submission_dqi as v
P='1708540260c05931d0a35edf911507cc100b1f99bec0b0a24788ccee3efde100'
spec=v.ProblemSpecDQI.benchmark_instance(); tab=v.FieldTables(km.GF2Field(12))
weights=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
def pack(a):return ((a[:,:,None]>>np.arange(12,dtype=np.uint16))&1).reshape(len(a),-1).T.astype(bool)
def chart(seed, broad):
 rng=np.random.default_rng(seed);n=256;sy=np.zeros((n,70),np.uint16);m=rng.integers(0,4096,(n,4095),dtype=np.uint16);phase=np.zeros(n,bool)
 powers=np.arange(1,71)[:,None]
 for i in range(n):
  w=i%36
  if broad:pos=rng.choice(4095,w,replace=False)
  else:
   lo=max(0,w-33);hi=min(w,2);u=lo+(i//36)%(hi-lo+1)
   pos=np.r_[rng.choice(33,w-u,replace=False),33+rng.choice(4062,u,replace=False)].astype(int)
  if w:
   e=rng.integers(1,4096,w,dtype=np.uint16)
   sy[i]=np.bitwise_xor.reduce(tab.antilog[(tab.log[e]+powers*pos)%4095],axis=1)
   phase[i]=sum(int(x).bit_count() for x in (e&m[i,pos]))&1
 return sy,m,phase
def main():
 path=Path(sys.argv[1]);mode=sys.argv[2];dst=Path(sys.argv[3])
 c=km.Circuit.from_file(str(path),format='kmb');print('loaded',c.num_qubits,len(c),flush=True)
 q=km.array([km.q(i) for i in range(840)]);a=km.array([km.q(i) for i in range(840,c.num_qubits)])
 b=km.array([km.b(i) for i in range(49140)])
 rows=[]
 tasks=[]
 if mode=='kernel':
  for broad in [False,True]:
   for rep in range(2):tasks.append((f'chart-{broad}-{rep}',*chart(22830+rep,broad),17+56*rep))
 else:
  for salt in ['', 'notebook-verification']:
   rr=np.random.SeedSequence(v._initial_seed(P,salt),pool_size=8).generate_state(3200,dtype=np.uint64).reshape(400,2,4)
   for i,pair in enumerate(rr[:2]):
    ds,ms=[int.from_bytes(x,'little') for x in pair]
    tasks.append((f'{salt or "default"}-{i}',*v.sample_shots(spec,tab,np.random.default_rng(ds),256,weights),ms))
 for name,sy,m,expected,seed in tasks:
  sim=km.Simulator(batch_size=len(sy),debug_print=False,counting_operations=True,seed=seed)
  sim.use_same_registers_as(c);qs,bs=pack(sy),pack(m)
  sim.write_across_shots(q,qs);sim.write_across_shots(b,bs);sim.do(c)
  state=(sim.read_across_shots(q)!=qs).any(axis=0);anc=sim.read_across_shots(a).any(axis=0);mask=(sim.read_across_shots(b)!=bs).any(axis=0)
  phase=sim.read_phase_flipped_across_shots();stats=dict(sim.operation_statistics())
  row=dict(name=name,n=len(sy),paid=sum(int(stats.get(x,0)) for x in ('CCX','CCZ','CSWAP')),state=int(state.sum()),ancilla=int(anc.sum()),mask=int(mask.sum()),phase=int((phase!=expected).sum()),phase_bits=np.packbits(phase,bitorder='little').tobytes().hex(),state_bits=np.packbits(state|anc,bitorder='little').tobytes().hex())
  rows.append(row);print(json.dumps(row),flush=True);dst.write_text(json.dumps(rows,indent=2)+'\n');del sim;gc.collect()
if __name__=='__main__':main()
