"""Independent KickMix replay of complete 10Q examples. Compare exact phases."""
from fractions import Fraction
import json
import kickmix as km
import numpy as np


def run(name):
    c=km.Circuit.from_file('example_'+name+'.kmb')
    n=32768
    xs=np.arange(n)%32
    tape=((xs[None,:]>>np.arange(5)[:,None])&1).astype(bool)
    sim=km.Simulator(batch_size=n,seed=20261212,debug_print=False,counting_operations=True)
    sim.write_across_shots(c.register_data['x'],tape)
    sim.do(c)
    assert np.array_equal(sim.read_across_shots(c.register_data['x']),tape)
    assert not sim.read_across_shots(km.array([km.q(i) for i in range(5,10)])).any()
    for i in range(n):
        a,b,c1,d,e=map(int,tape[:,i])
        values=(a*b*d,a*b*e,a*c1*d,a*c1*e)
        desired=Fraction(sum(v<<(4-j) for j,v in enumerate(values))+(sum(values)%2),256)
        assert (sim.read_shot_phase(i)-desired)%2==0
    st=sim.operation_statistics()
    assert st.num_z_pow(min_clifford_hierarchy_level=4)==5*n
    return dict(shots=n,mean_paid=st.num_toffoli_like/n,output_errors=0,
                phase_errors=0,rotations=5,reaction_depth=c.reaction_depth())


if __name__=='__main__':
    print(json.dumps({m:run(m) for m in ('separate','tree','keep')},indent=2))
