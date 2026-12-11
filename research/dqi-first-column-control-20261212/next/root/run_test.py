"""Independent native simulation on structured supports and common random inputs."""
from decoder import *
from simple import bm
from audit import EX,LG,fixtures,moments,prod,divide,m,value
from time import monotonic
spec=vd.ProblemSpecDQI.benchmark_instance()
ft=vd.FieldTables(km.GF2Field(12))
assert list(ft.antilog)==EX[:4095]
def cases():
    rng=np.random.default_rng(20261212)
    M=rng.integers(0,4096,(256,4095))
    y=[];rows=[];wt=Counter()
    for i,(_,xs,es,ma) in enumerate(fixtures()):
        wt[len(xs)]+=1
        M[i,[LG[x] for x in xs]]=ma
        y.append(sum((a&e).bit_count() for a,e in zip(ma,es))%2)
        rows.append(moments(xs,es))
        p,c,_=bm(rows[-1])
        assert p==[0]*(35-len(xs))+prod(xs)
        for x,e in zip(xs,es):
            assert m(m(x,x),m(value(c,x),m(e,value(divide(p,x),x))))==1
    assert len(wt)==36
    yield 'structured',np.array(rows),M,np.array(y,dtype=bool)
    rng=np.random.default_rng(20261212)
    for i in range(4):yield 'batch'+str(i),*vd.sample_shots(spec,ft,rng,256)
def simulate(c,S,M,Y,prefix=False,wr=False):
    Q,B,A=vd.validate_registers(c,spec)
    q=km.array(Q);b=km.array(B)
    sim=km.Simulator(batch_size=256,seed=37,counting_operations=True)
    sim.use_same_registers_as(c);M0=vd.to_bits(M,12)
    sim.write_across_shots(q,vd.to_bits(S,12))
    sim.write_across_shots(b,M0)
    sim.do(c)
    if prefix:
        A=km.array([km.q(i) for i in range(840,889)])
        Y=np.zeros_like(Y)
        pc=[bm(s.tolist())[:2] for s in S]
        if wr:
            from audit import m
            def coeff(p,z):
                w=[0]*35
                for i,u in enumerate(p):
                    for j,v in enumerate(z):
                        if (i+j)%2:w[(i+j)//2]^=m(u,v)
                return w
            pc=[(p,coeff(p,z)) for p,z in pc]
        S=np.asarray([p[:35]+z+[0]*(35-len(z)) for p,z in pc])
    Aerr=sim.read_across_shots(A).any(axis=0)
    perr=sim.read_phase_flipped_across_shots()^Y
    serr=sim.read_across_shots(q)!=vd.to_bits(S,12)
    merr=(sim.read_across_shots(b)!=M0).any(axis=0)
    if serr.any():
        obs=sim.read_across_shots(q).T.reshape(-1,70,12)@(1<<np.arange(12))
        i=np.flatnonzero(serr.any(axis=0))[0];print('error',i,obs[i],S[i],file=sys.stderr)
    return dict(shots=256,wrong_words=int(serr.reshape(70,12,-1).any(axis=1).sum()),
        register_errors=int(serr.any(axis=0).sum()),phase_errors=int(perr.sum()),
        scratch_errors=int(Aerr.sum()),mask_errors=int(merr.sum()),
        executed_paid_per_shot=sim.operation_statistics().num_toffoli_like/256)
def native(base):
    prefix=km.Circuit.from_file(str(HERE/(base+'prefix.kmb')),format='kmb')
    full=km.Circuit.from_file(str(HERE/(base+'full.kmb')),format='kmb')
    out=dict(sha256=sha(HERE/(base+'full.kmb')),seed=20261212,sim_seed=37,prefix_scratch_checked='840..888',full_scratch_checked='all',tests=[])
    for label,S,M,Y in cases():
        rec=dict(panel=label,input_sha256=hashlib.sha256(S.tobytes()+M.tobytes()+Y.tobytes()).hexdigest())
        for key,c in [('prefix',prefix),('full',full)]:
            rec[key]=r=simulate(c,S,M,Y,key=='prefix',base.startswith('wr'))
            print(key,label,r,flush=True)
            assert not sum(v for k,v in r.items() if k.endswith('errors'))
        out['tests'].append(rec)
        (HERE/(base+'native.json')).write_text(json.dumps(out,indent=2)+'\n')
def official(base):
    full=km.Circuit.from_file(str(HERE/(base+'full.kmb')),format='kmb')
    for salt in ('','notebook-verification'):
        s=monotonic();print('start',salt,flush=True)
        result=vd.verify(full,spec,salt=salt,max_workers=6)
        print(salt,monotonic()-s,result,flush=True)
        (HERE/(base+(salt or 'default')+'.json')).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    base=sys.argv[2] if len(sys.argv)>2 else ''
    if sys.argv[1] in ('test','all'):native(base)
    if sys.argv[1] in ('verify','all'):official(base)
