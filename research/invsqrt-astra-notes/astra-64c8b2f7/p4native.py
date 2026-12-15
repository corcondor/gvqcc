from pathlib import Path
import sys
import numpy as np
import kickmix as km
from collections import Counter
def run(p,parent,shot=65536):
    sys.path.insert(0,sys.argv[3] if len(sys.argv)>3 else str(Path(parent).parent.parent/'verifiers'/'invsqrt'))
    import verify_submission_invsqrt as V
    spec=V.ProblemSpecInvSqrt.for_n_p(10,shots_per_x=64)
    rng=np.random.default_rng(1453)
    xs=rng.integers(1,spec.max_x+1,shot,dtype=np.uint64)
    xs[:4096]=np.arange(1,4097,dtype=np.uint64)
    xs1=np.load('p4_trace.npz')['x']
    assert len(xs1)==18137
    xs[4096:4096+len(xs1)]=xs1
    print('native samples',shot,'projected representatives',len(xs1),'simulator seed',175)
    for j,file in enumerate((parent,p)):
        c=km.Circuit.from_file(str(file))
        xq,sq=V.validate_registers(c,spec)
        sim=km.Simulator(batch_size=shot,debug_print=False,counting_operations=True,seed=175)
        sim.clear_for_shot()
        sim.write_across_shots(xq,V.to_bits(xs,spec.width))
        sim.do(c)
        data=V.from_bits(sim.read_across_shots(xq))^xs
        scratch=sim.read_across_shots(sq)
        phase=np.array([V.half_turns_to_units(sim.read_shot_phase(i))for i in range(shot)],dtype=np.uint64)
        counts=sim.operation_statistics()
        print('run',__import__('hashlib').sha256(Path(file).read_bytes()).hexdigest(),'paid',counts.num_toffoli_like/shot,'T',counts.num_t_like/shot,'data errors',np.count_nonzero(data),'scratch',np.count_nonzero(scratch))
        assert not data.any() and not scratch.any()
        if j==0:old=phase
        else:
            print('phase errors',np.count_nonzero(phase^old))
            bad=np.flatnonzero((phase!=old)|(data!=0)|scratch.any(axis=0))
            for i in bad[:20]: print(i,xs[i],hex(int(phase[i])^int(old[i])),np.flatnonzero(scratch[:,i]))
            assert not bad.size
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
