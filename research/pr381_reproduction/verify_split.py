"""Adapt official verification to scope-neutral KMB segments. Same sampler,
SeedSequence, Simulator, error and cost functions. Explicit fixed seed.
Not the original unmodified verifier; do not present as competition result."""
import struct,json,time,hashlib,os,sys,tempfile
from pathlib import Path
import numpy as np,kickmix as km
from verify_submission_dqi import (ProblemSpecDQI, FieldTables, optimal_dqi_weights,sample_shots,to_bits,validate_registers,clopper_pearson_upper_bound,repetition_overhead)
from importlib.metadata import version
assert version('kickmix')=='1.0.0'
p,index,out=sys.argv[1:4];nb=int(sys.argv[4]) if len(sys.argv)>4 else 8
bs=256;seed=20261129;N=nb*bs;spec=ProblemSpecDQI.benchmark_instance(num_shots=N)
weights=optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2;tables=FieldTables(km.GF2Field(spec.degree));seeds=np.random.SeedSequence(seed,pool_size=8).generate_state(8*nb,dtype=np.uint64).reshape(-1,2,4)
inputs=[];sims=[];t0=time.monotonic();lines=[list(map(int,l.split())) for l in Path(index).read_text().splitlines()]
for i in range(nb):
 a,b=map(lambda x:int.from_bytes(x,'little'),seeds[i]);s,m,ph=sample_shots(spec,tables,np.random.default_rng(a),bs,weights);inputs.append((to_bits(s,spec.degree),to_bits(m,spec.degree),ph,b))
with open(p,'rb') as f,tempfile.TemporaryDirectory(dir='.') as td:
 head=f.read(104);_,Q,B,nreg=struct.unpack_from('<4I',head,16);assert Q==900
 regs=[];pk={}
 while x:=f.read(16):
  k,l=struct.unpack('<QQ',x);a=f.tell()
  if k==0:regs.append(f.read(l))
  else:pk[k]=(a,l);f.seek(l,1)
 assert len(regs)==nreg and lines[-1][1]==struct.unpack_from('<Q',head,32)[0]
 tmp=td+'/chunk.kmb'
 for j,line in enumerate(lines):
  start,end,sg,eg=line[:4];coords=dict(zip(range(2,10),zip(line[4::2],line[5::2])));counts=[0]*9;counts[0]=end-start+int(sg>=0)+int(eg>=0)+4
  for i,k in enumerate([2,5,7,8,9],1):a,b=coords[k];counts[i]=b-a
  counts[3]+=2;counts[4]+=2;counts[5]+=int(sg>=0)
  with open(tmp,'wb') as o:
   o.write(head[:32]+struct.pack('<9Q',*counts))
   def packet(k,data):o.write(struct.pack('<QQ',k,len(data)));o.write(data)
   for r in regs:packet(0,r)
   f.seek(pk[1][0]+start);d=f.read(end-start);packet(1,(b'\x81' if sg>=0 else b'')+d+(b'\x01' if eg>=0 else b'')+bytes([17,17,66,66]))
   for k in range(2,10):
    a,b=coords[k];f.seek(pk[k][0]+4*a);d=f.read(4*(b-a))
    if k==9 and sg>=0:d=struct.pack('<I',sg)+d
    if k==7:d+=struct.pack('<II',Q-1,Q-1)
    if k==8:d+=struct.pack('<II',B-1,B-1)
    packet(k,d)
   for k in [10,11]:f.seek(pk[k][0]);packet(k,f.read(pk[k][1]))
  c=km.Circuit.from_file(tmp);assert c.num_qubits==Q
  if not sims:
   q,e,anc=validate_registers(c,spec);q,e=km.array(q),km.array(e)
   for X,Y,_,sd in inputs:
    sim=km.Simulator(batch_size=bs,seed=sd,debug_print=False,counting_operations=True);sim.use_same_registers_as(c);sim.write_across_shots(q,X);sim.write_across_shots(e,Y);sims.append(sim)
  for sim in sims:sim.do(c)
  del c
  if j%4==0 or j+1==len(lines):print('chunk',j+1,len(lines),'elapsed',round(time.monotonic()-t0,1),flush=True)
 results=[]
 for sim,(X,Y,P,_) in zip(sims,inputs):
  d=(sim.read_across_shots(q)!=X).any(0);a=sim.read_across_shots(anc).any(0);v=d|a;ph=sim.read_phase_flipped_across_shots()^P;m=(sim.read_across_shots(e)!=Y).any(0)
  results.append({'restoration':int(d.sum()),'dirty':int(a.sum()),'mask':int(m.sum()),'raw_phase':int(ph.sum()),'official_value':int(v.sum()),'official_phase':int((ph&~v).sum()),'paid':int(sim.operation_statistics().num_toffoli_like)})
 sums={k:sum(r[k] for r in results) for k in results[0]};err=sums['official_value']+sums['official_phase'];eps=clopper_pearson_upper_bound(err,N);R=repetition_overhead(eps) if eps<1/16 else None
 rec={'scope':'official-source sampler, explicit common seed, 256-shot batches, actual KickMix 1.0.0, scope-neutral segmented execution; not standard 102400-shot verification or Kaggle score','seed':seed,'shots':N,'batch_size':bs,'num_qubits':Q,'num_bits':B,'ops':struct.unpack_from('<Q',head,32)[0],'static_paid':struct.unpack_from('<Q',head,40)[0],'mean_paid':sums['paid']/N,'effective_error_rate':eps,'repetition_factor':R,'cost_on_this_panel':R*Q**2*sums['paid']/N if R else None,'results':results,**sums,'seconds':time.monotonic()-t0}
 Path(out).write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2),flush=True)
