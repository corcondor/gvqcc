"""Exercise low.kmb in KickMix after a CPU calculation of V."""
import sys
sys.dont_write_bytecode=True
from verify_phase import *
from bezout_pair import inverse_mod,divrem,mul
def pair(s):
    if '--wr' in sys.argv:
        D,C=encoding.unpack(encoding.encode(s)[0])
        A=mul(D,C)
        W=[A[i] if i<len(A) else 0 for i in range(1,70,2)]
        return D[:-1]+W
    D,_,_=a.decode(s,32); degree=len(D)-1
    if degree:
        deriv=a.trim([D[i] if (i&1) else 0 for i in range(1,len(D))])
        N=a.transform(s,D)
        V=divrem(mul([0]+N,inverse_mod(deriv,D)),D)[1]
    else:V=[]
    return [0]*(35-degree)+D[:-1]+V+[0]*(35-len(V))
def main():
    name='wr' if '--wr' in sys.argv else 'low'
    path=HERE/(name+'.kmb')
    info=json.loads((HERE/(name+'_build.json')).read_text())
    assert info['sha256']==digest(path)
    c=km.Circuit.from_file(path,format='kmb')
    spec=vd.ProblemSpecDQI.benchmark_instance()
    q,b,scratch=vd.validate_registers(c,spec)
    assert q==[km.q(i) for i in range(840)] and b==[km.b(i) for i in range(49140)]
    q=km.array(q); b=km.array(b)
    assert c.num_qubits==info["Q"] and c.num_bits==49141
    print(len(c),c.operation_statistics(),flush=True)
    tables=vd.FieldTables(km.GF2Field(12))
    assert tables.antilog.tolist()==a.EX[:4095]
    rng=np.random.default_rng(20261212)
    scope='phase on CPU-prepared D*,V only, where V(x)=x^2 e(x) at roots.' if name=='low' else 'phase on CPU-prepared D*,W only, W_i=(D* C)_(2i+1) in standard field coordinates.'
    report={'scope':scope,'circuit':info,
            'verifier_sha256':digest(vd.__file__),'kickmix_sha256':digest(km.__file__),
            'sampler_seed':20261212,'structured_seed':71089,'panels':[]}
    for k in [-1,0,1,2,3]:
        if k<0:S,M,Y=structured(np.random.default_rng(71089))
        else:S,M,Y=vd.sample_shots(spec,tables,rng,256)
        W=np.asarray([pair(s.tolist()) for s in S],dtype=np.int64)
        qi=vd.to_bits(W,12);mi=vd.to_bits(M,12)
        for seed in (81,307):
            sim=km.Simulator(batch_size=256,counting_operations=True,seed=seed)
            sim.use_same_registers_as(c)
            sim.write_across_shots(q,qi);sim.write_across_shots(b,mi)
            sim.do(c)
            err=np.flatnonzero(sim.read_phase_flipped_across_shots()!=Y)
            pe=sim.operation_statistics().num_toffoli_like
            r=dict(panel='structured' if k<0 else 'official_sample_'+str(k),seed=seed,N=len(S),
                   phase_errors=len(err),value_errors=int((sim.read_across_shots(q)!=qi).any(axis=0).sum()),
                   workspace_errors=int(sim.read_across_shots(scratch).any(axis=0).sum()),
                   mask_errors=int((sim.read_across_shots(b)!=mi).any(axis=0).sum()),
                   classical_workspace_errors=int(sim.read_across_shots(km.array([km.b(49140)])).sum()),
                   total_paid=pe,mean_paid=pe/len(S),pair_sha256=hashlib.sha256(W.astype('<u2').tobytes()).hexdigest())
            print(k,r,flush=True)
            report['panels'].append(r)
            assert not any(r[t] for t in ('phase_errors','value_errors','workspace_errors','mask_errors','classical_workspace_errors'))
            assert pe==info['paid']*len(S)
    report['max_rss_kib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    (HERE/(name+'_verify.json')).write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
