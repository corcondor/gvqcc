"""Paired DQI test for position-16 truncation plus consistent uncomputation.

Original code, Apache-2.0, adapted from this account's paired_s20.py. Four
predeclared seeds; all outcomes retained. Not a universal equivalence proof.
"""
import csv,hashlib,json,sys
from pathlib import Path
import numpy as np
PARENT_SHA='6f78ecdd636051d4d2dd8f24aaece1d454eb220aaf0df2c1d64c3d96fe22081d'
CHILD_SHA='6faebf1cc1f0920ca413b59d484f61d7ef281cde4e4cc135765663842e9d177d'
SEEDS=(21001,21002,21003,21004)

def measure(parent_path,child_path,competition,output,seeds_to_run=SEEDS):
    sys.path[:0]=[str(Path(competition)/'kickmix'),str(Path(competition)/'verifiers')]
    import kickmix as km
    from dqi import verify_submission_dqi as vd
    hashes=[]
    for path in (parent_path,child_path):
        with Path(path).open('rb') as f:hashes.append(hashlib.file_digest(f,'sha256').hexdigest())
    assert hashes==[PARENT_SHA,CHILD_SHA]
    spec=vd.ProblemSpecDQI.benchmark_instance();tables=vd.FieldTables(km.GF2Field(12))
    probs=vd.optimal_dqi_weights(4095,35,12,2016)**2
    circuits=[km.Circuit.from_file(str(p)) for p in (parent_path,child_path)]
    layouts=[vd.validate_registers(c,spec) for c in circuits]
    def run(j,shots,seed):
        c=circuits[j];sq,bq,aq=layouts[j];syn,mb,phase=shots
        sim=km.Simulator(batch_size=256,seed=seed,counting_operations=True);sim.use_same_registers_as(c)
        bits=vd.to_bits(syn,12);sim.write_across_shots(km.array(sq),bits)
        sim.write_across_shots(km.array(bq),vd.to_bits(mb,12));sim.do(c)
        vals=sim.read_across_shots(km.array(sq));junk=sim.read_across_shots(aq)
        phases=sim.read_phase_flipped_across_shots();ve=(vals^bits).any(0)|junk.any(0)
        pe=(phases^phase)&~ve
        return ve,pe,vals,junk,phases,int(sim.operation_statistics().num_toffoli_like)
    rows=[]
    if Path(output).exists():
        rows=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(Path(output).open())]
    for seed in seeds_to_run:
        if sum(r['seed']==seed for r in rows)==400:continue
        schedule=np.random.SeedSequence(seed,pool_size=8).generate_state(3200,dtype=np.uint64).reshape(-1,2,4)
        def work(i):
            rs=int.from_bytes(schedule[i,0],'little');ss=int.from_bytes(schedule[i,1],'little')
            shots=vd.sample_shots(spec,tables,np.random.default_rng(rs),256,probs)
            av,ap,ax,aj,af,ta=run(0,shots,ss);bv,bp,bx,bj,bf,tb=run(1,shots,ss)
            a,b=av|ap,bv|bp;different=(ax!=bx).any(0)|(aj!=bj).any(0)|(af!=bf)
            return dict(seed=seed,batch_index=i,shots=256,parent_value_errors=int(av.sum()),
                        parent_phase_errors=int(ap.sum()),child_value_errors=int(bv.sum()),
                        child_phase_errors=int(bp.sum()),shared_failures=int((a&b).sum()),
                        child_only=int((b&~a).sum()),parent_only=int((a&~b).sum()),
                        state_disagreements=int(different.sum()),parent_toffoli_total=ta,
                        child_toffoli_total=tb,total_toffoli_saving=ta-tb)
        batch=vd._run_parallel(work,list(range(400)),4);rows.extend(batch)
        with Path(output).open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
        print(seed,{k:sum(r[k] for r in batch) for k in ('shots','shared_failures','child_only','parent_only','state_disagreements','total_toffoli_saving')},flush=True)
    summary={k:sum(r[k] for r in rows) for k in ('shots','shared_failures','child_only','parent_only','state_disagreements','total_toffoli_saving')}
    summary.update(parent_sha256=hashes[0],child_sha256=hashes[1],seeds=list(seeds_to_run))
    Path(str(output)+'.summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    return rows

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--parent',required=True);p.add_argument('--child',required=True)
    p.add_argument('--competition',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    measure(a.parent,a.child,a.competition,a.output)
