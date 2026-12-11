"""Native replay of the standalone KMB after CPU encoding. No raw-syndrome score."""
import sys, hashlib, json, time, collections, resource
from pathlib import Path
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path[:0]=[str(ROOT/'dqi'),str(ROOT/'inputs/runtime_native'),str(ROOT/'inputs/official_verifiers/dqi'),str(HERE.parent/'encoding')]
import kickmix as km, verify_submission_dqi as vd
import audit as a
import encoding
import numpy as np
def digest(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def structured(rng):
    rows=[]
    for j in range(256):
        w=j%36
        if j==0:x=a.EX[:4095:117]
        elif j==1:x=list(range(1,36))
        elif j==2:x=[4095]
        elif j<40:x=list(range(1,w+1))
        else:x=list(map(int,rng.choice(np.arange(1,4096),size=w,replace=False)))
        amps=rng.integers(1,4096,len(x)).tolist()
        mask=rng.integers(0,4096,4095).tolist()
        ph=a.phase([mask[a.LG[t]] for t in x],amps)
        rows.append((a.moments(x,amps),mask,ph))
    return map(np.asarray,zip(*rows))
def run():
    st=time.monotonic()
    tower='--tower' in sys.argv
    path=HERE/('tower_phase.kmb' if tower else 'bezout_phase.kmb')
    name='tower' if tower else 'phase'
    info=json.loads((HERE/(name+'_build.json')).read_text())
    assert info['sha256']==digest(path)
    c=km.Circuit.from_file(path,format='kmb')
    spec=vd.ProblemSpecDQI.benchmark_instance()
    q,b,scratch=vd.validate_registers(c,spec)
    assert q==[km.q(i) for i in range(840)] and b==[km.b(i) for i in range(49140)]
    q=km.array(q); b=km.array(b)
    assert c.num_qubits==info["Q"] and c.num_bits==49140
    print(len(c),c.operation_statistics(),flush=True)
    tables=vd.FieldTables(km.GF2Field(12))
    assert tables.antilog.tolist()==a.EX[:4095]
    rng=np.random.default_rng(20261212)
    report={'scope':'native phase on CPU-encoded D*,C only. No raw syndrome evaluation.','circuit':info,
            'verifier_sha256':digest(vd.__file__),'kickmix_sha256':digest(km.__file__),
            'sampler_seed':20261212,'structured_seed':71089,'panels':[]}
    for k in [-1,0,1,2,3]:
        if k<0:S,M,Y=structured(np.random.default_rng(71089))
        else:S,M,Y=vd.sample_shots(spec,tables,rng,256)
        wire=[encoding.encode(s.tolist())[0] for s in S]
        qi=np.unpackbits(np.frombuffer(b''.join(wire),dtype=np.uint8).reshape(256,105),axis=1,bitorder='little').T
        mi=vd.to_bits(M,12)
        qin=np.asarray(qi,dtype=bool)
        sim=km.Simulator(batch_size=256,counting_operations=True,seed=81)
        sim.use_same_registers_as(c)
        sim.write_across_shots(q,qin);sim.write_across_shots(b,mi)
        sim.do(c)
        err=np.flatnonzero(sim.read_phase_flipped_across_shots()!=Y)
        pe=sim.operation_statistics().num_toffoli_like
        r=dict(panel='structured' if k<0 else 'official_sample_'+str(k),N=len(S),
               phase_errors=len(err),value_errors=int((sim.read_across_shots(q)!=qin).any(axis=0).sum()),
               workspace_errors=int(sim.read_across_shots(scratch).any(axis=0).sum()),
               mask_errors=int((sim.read_across_shots(b)!=mi).any(axis=0).sum()),
               total_paid=pe,mean_paid=pe/len(S),pair_sha256=hashlib.sha256(b''.join(wire)).hexdigest())
        print(k,r,'time',time.monotonic()-st,flush=True)
        report['panels'].append(r)
        assert not any(r[t] for t in ('phase_errors','value_errors','workspace_errors','mask_errors'))
        assert pe==info['paid']*len(S)
    report['max_rss_kib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    (HERE/(name+'_verify.json')).write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':run()
