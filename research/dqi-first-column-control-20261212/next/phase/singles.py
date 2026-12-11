"""All single-error positions and every basis amplitude with a nonzero expected phase."""
import sys
sys.dont_write_bytecode=True
from verify_phase import *
def main():
    name='wr' if '--wr' in sys.argv else 'low'
    path=HERE/(name+'.kmb'); info=json.loads((HERE/(name+'_build.json')).read_text())
    assert info['sha256']==digest(path)
    c=km.Circuit.from_file(path,format='kmb')
    q,b,s=vd.validate_registers(c,vd.ProblemSpecDQI.benchmark_instance())
    q=km.array(q);b=km.array(b)
    rng=np.random.default_rng(356130)
    counts=collections.Counter()
    start=time.monotonic()
    for lo in range(0,49140,256):
        n=min(49140-lo,256)
        IDs=np.arange(lo,lo+n)
        xs=[a.EX[i//12] for i in IDs]
        W=np.zeros((n,70),dtype=np.int64);W[:,34]=xs
        W[:,35]=[a.m(a.m(x,x),1<<(int(i)%12)) for x,i in zip(xs,IDs)]
        if name=='wr': W[:,35]=[a.inverse(int(t)) for t in W[:,35]]
        qin=vd.to_bits(W,12)
        mask=rng.integers(0,2,(49140,n),dtype=np.uint8).astype(bool)
        mask[IDs,np.arange(n)]=True
        sim=km.Simulator(batch_size=n,counting_operations=True,seed=lo+2026)
        sim.use_same_registers_as(c)
        sim.write_across_shots(q,qin);sim.write_across_shots(b,mask)
        sim.do(c)
        counts.update(N=n,phase_errors=int((~sim.read_phase_flipped_across_shots()).sum()),
            value_errors=int((sim.read_across_shots(q)!=qin).any(axis=0).sum()),
            mask_errors=int((sim.read_across_shots(b)!=mask).any(axis=0).sum()),
            scratch_errors=int(sim.read_across_shots(s).any(axis=0).sum()),
            classical_scratch_errors=int(sim.read_across_shots(km.array([km.b(49140)])).sum()),
            paid=sim.operation_statistics().num_toffoli_like)
        assert counts['paid']==counts['N']*info['paid']
        assert not any(counts[t] for t in counts if t.endswith('errors')),counts
    out={'scope':'All 4095 positions x 12 basis amplitudes. One error. Independent random mask bits with matching diagonal forced to 1. Encoded inputs given directly.',
         'kmb_sha256':info['sha256'],'mask_seed':356130,'counts':dict(counts)}
    print(out,time.monotonic()-start,flush=True)
    (HERE/('wr_singles.json' if name=='wr' else 'singles.json')).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
