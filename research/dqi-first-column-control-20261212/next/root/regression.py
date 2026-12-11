"""Extra raw-input tests, including a replay of the historical shot seeds.
Use the independent, unmodified verifier for the official score receipts.
"""
from run_test import *
from random import Random
from audit import inverse,phase
import dataclasses
OLD='61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85'
SOURCE='https://github.com/corcondor/gvqcc/blob/research/889q-selective-risk-two-hankel-20261211/research/889q-selective-risk-20261211/RESULT.md'
def forced():
    rng=Random(20261213);mg=np.random.default_rng(312057)
    for w in range(36):
        for v in range(max(1,w)):
            xs=rng.sample(range(1,4096),w)
            ys=list(map(inverse,xs));p=prod(ys)
            es=[m(EX[(LG[y]*(w-1-v))%4095],inverse(m(EX[(71*LG[x])%4095],m(y,value(divide(p,y),y))))) for x,y in zip(xs,ys)]
            s=moments(xs,es)
            assert not w or (s[-v-1] and not any(s[70-v:]))
            mask=mg.integers(0,4096,4095)
            yield s,mask,phase([int(mask[LG[x]]) for x in xs],es)
def execute(base):
    path=HERE/(base+'full.kmb')
    c=km.Circuit.from_file(str(path),format='kmb')
    q,b,a=vd.validate_registers(c,spec)
    q=km.array(q);b=km.array(b);cl=km.array([km.b(i) for i in range(49140,c.num_bits)])
    probs=vd.optimal_dqi_weights(4095,35,12,2016)**2
    def test(data,seed):
        S,M,Y=data;n=len(S)
        s0=vd.to_bits(S,12);m0=vd.to_bits(M,12)
        sim=km.Simulator(batch_size=n,seed=seed,counting_operations=True)
        sim.use_same_registers_as(c);sim.write_across_shots(q,s0);sim.write_across_shots(b,m0)
        sim.do(c)
        errors=dict(shots=n,phase_errors=int((sim.read_phase_flipped_across_shots()^Y).sum()),
            syndrome_errors=int((sim.read_across_shots(q)^s0).any(axis=0).sum()),
            ancilla_errors=int(sim.read_across_shots(a).any(axis=0).sum()),
            public_errors=int((sim.read_across_shots(b)^m0).any(axis=0).sum()),
            classical_work_errors=int(sim.read_across_shots(cl).any(axis=0).sum()) if len(cl) else 0,
            paid=int(sim.operation_statistics().num_toffoli_like),positive_targets=int(Y.sum()))
        return errors
    def task(seeds):
        r,s=seeds
        return test(vd.sample_shots(spec,ft,np.random.default_rng(r),256,probs),s)
    def summarize(results):
        ret=Counter()
        for z in results:ret.update(z)
        ret['mean_paid']=ret['paid']/ret['shots']
        print(dict(ret),flush=True)
        return dict(ret)
    def replay(digest,salt):
        seed=vd._initial_seed(digest,salt)
        v=np.random.SeedSequence(seed,pool_size=8).generate_state(8*400,dtype=np.uint64).reshape(-1,2,4)
        tasks=[(int.from_bytes(r,'little'),int.from_bytes(s,'little')) for r,s in v]
        return dict(source_sha256=digest,salt=salt,seeds_sha256=hashlib.sha256(v.tobytes()).hexdigest(),**summarize(vd._run_parallel(task,tasks,6)))
    out=dict(scope='Native KickMix replay with explicit public and classical work checks. Not a score. No rerun of 61c77130 binary.',historical_reference=SOURCE,
             sha256=sha(path),verifier_sha256=sha(vd.__file__),kickmix_sha256=sha(km.__file__),replays=[])
    samples=list(forced());assert len(samples)==631
    out['forced']=summarize([test([np.asarray(col) for col in zip(*samples[i:i+256])],92) for i in range(0,631,256)])
    for digest in (OLD,sha(path)):
        for salt in ('','notebook-verification'):
            out['replays'].append(replay(digest,salt))
            (HERE/(base+'regression.json')).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':execute(sys.argv[1] if len(sys.argv)>1 else 'wr_')
