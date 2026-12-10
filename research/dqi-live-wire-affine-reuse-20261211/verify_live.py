#!/usr/bin/env python3
"""Paired Native KickMix replay of full tapes, plus fresh candidate-salt samples.
Source verifier is the competition verifier bundled in the pinned reconstruction archive.
Does not use any sampled input to choose circuit transformations.
"""
import argparse, hashlib, json, sys
from pathlib import Path
import numpy as np
import kickmix as km
p=argparse.ArgumentParser()
p.add_argument("parent",type=Path)
p.add_argument("candidate",type=Path)
p.add_argument("verifier_dir",type=Path)
p.add_argument("--matched-batches",type=int,default=4)
p.add_argument("--salt-batches",type=int,default=2)
p.add_argument("--output",type=Path,default=Path("native.json"))
a=p.parse_args()
sys.path.insert(0,str(a.verifier_dir.resolve()))
import verify_submission_dqi as v
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
H0,H1=map(sha,[a.parent,a.candidate])
spec=v.ProblemSpecDQI.benchmark_instance(num_shots=256)
tables=v.FieldTables(km.GF2Field(spec.degree))
def load(path):
    c=km.Circuit.from_file(str(path),format="kmb")
    sq,mb,anc=v.validate_registers(c,spec)
    return c,km.array(sq),km.array(mb),km.array(anc)
parent,candidate=map(load,[a.parent,a.candidate])
def run(C,S,M,T,seed):
    c,q,b,anc=C
    sim=km.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(c)
    s0=v.to_bits(S,12);m0=v.to_bits(M,12)
    sim.write_across_shots(q,s0);sim.write_across_shots(b,m0)
    sim.do(c)
    sq=sim.read_across_shots(q)
    aq=sim.read_across_shots(anc)
    bm=sim.read_across_shots(b)
    phase=sim.read_phase_flipped_across_shots()
    ve=(sq!=s0).any(axis=0)|(aq!=0).any(axis=0)
    stats=sim.operation_statistics()
    row={"paid":int(stats.num_toffoli_like),"syndrome":int((sq!=s0).any(axis=0).sum()),"ancilla":int((aq!=0).any(axis=0).sum()),"mask":int((bm!=m0).any(axis=0).sum()),"value":int(ve.sum()),"phase":int(((phase!=T)&~ve).sum()),"raw_phase":int((phase!=T).sum())}
    return row,(sq,aq,bm,phase)
def sample_balanced():
    rng=np.random.default_rng(202612110815)
    M=rng.integers(0,4096,size=(256,4095),dtype=np.int64)
    S=np.zeros((256,70),dtype=np.int64);T=np.zeros(256,dtype=bool)
    for i in range(256):
        w=i%36
        if not w:continue
        pos=rng.choice(4095,size=w,replace=False)
        val=rng.integers(1,4096,size=w)
        S[i]=np.bitwise_xor.reduce(tables.antilog[(tables.log[val][None,:]+np.arange(1,71)[:,None]*pos[None,:])%4095],axis=1)
        T[i]=sum(int(x).bit_count() for x in val&M[i,pos])%2
    return S,M,T
result={"parent_sha256":H0,"candidate_sha256":H1,"shots_per_batch":256,"paired":[],"fresh_salts":[]}
def flush():
    a.output.write_text(json.dumps(result,indent=2)+"\n")
def matched(label, S,M,T,seed):
    before,v0=run(parent,S,M,T,seed);after,v1=run(candidate,S,M,T,seed)
    row=dict(panel=label,before=before,after=after,output_mismatch=[int((x!=y).any(axis=0).sum()) if x.ndim>1 else int((x!=y).sum()) for x,y in zip(v0,v1)],paid_saving=(before["paid"]-after["paid"])/256)
    result["paired"].append(row);flush();print(json.dumps(row),flush=True)
for i in range(a.matched_batches):
    S,M,T=v.sample_shots(spec,tables,np.random.default_rng(202612110820+i),256)
    matched("natural-"+str(i),S,M,T,202612110825+i)
S,M,T=sample_balanced()
for i in range(2):matched("balanced-"+str(i),S,M,T,202612110900+i)
for salt in ("","notebook-verification"):
    seeds=np.random.SeedSequence(v._initial_seed(H1,salt),pool_size=8).generate_state(8*400,dtype=np.uint64).reshape(-1,2,4)
    for i in range(a.salt_batches):
        S,M,T=v.sample_shots(spec,tables,np.random.default_rng(int.from_bytes(seeds[i,0],"little")),256)
        row,_=run(candidate,S,M,T,int.from_bytes(seeds[i,1],"little"))
        row.update(salt=salt or "default",batch=i)
        result["fresh_salts"].append(row);flush();print(json.dumps(row),flush=True)
